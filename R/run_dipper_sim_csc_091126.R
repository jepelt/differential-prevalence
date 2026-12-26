library(tidyverse)
library(DiPPER)

data_file <- 'data_sim_091126.rds'

# Replicate blocks per template and sample size. One task per block, so the
# -> the array is 3 templates x 3 sample sizes x 2 blocks.
blocks <- 2

ci_prob <- 0.90 # = 1 - significance_level

symm = FALSE # Symmetric DiPPER or not

out_dir <- if(!symm){'res_dipper_091126'}else{'res_dipper_symm_091126'}
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)


# Run DiPPER -------------------------------------------------------------------
run_dipper <- function(assay, meta, symm, prob = ci_prob) {
  
  fit <- dipper(assay = t(assay),
                meta = meta,
                formula = ~ group,
                data.type = 'pa',
                read.depth = FALSE,
                symmetric = symm,
                min.present = 0,
                min.absent = 0,
                print.progress = 0)
  
  res <- summary(fit, prob = prob) |>
    as_tibble() |>
    select(taxon, est = log_or, lwr, upr, q = pseudo_q)
  
  return(list(res = res, fit = fit))
}

prior_pars <- function(fit) {
  
  na_row <- tibble(tau_med = NA_real_,
                   tau_sd = NA_real_,
                   nu_med = NA_real_,
                   nu_sd = NA_real_)
  
  draws <- try(as.data.frame(fit$draws), silent = TRUE)
  if (inherits(draws, 'try-error') || is.null(draws) || !ncol(draws)){
    return(na_row)}
  
  pick <- function(nm) {
    j <- grep(paste0('^', nm, '(\\[1\\])?$'), names(draws))
    if (!length(j)) return(c(NA_real_, NA_real_))
    x <- as.numeric(draws[[j[1]]])
    return(c(median(x, na.rm = TRUE), sd(x, na.rm = TRUE)))
  }
  
  tt <- pick('tau')
  nn <- pick('nu')
  
  return(tibble(tau_med = tt[1], tau_sd = tt[2],
                nu_med = nn[1], nu_sd = nn[2]))
}

dipper_diag <- function(fit) {
  
  d <- fit$diagnostics
  if (is.null(d)) return(tibble(max_rhat = NA_real_))
  
  res <- as_tibble(d[c('num_divergent', 'num_max_treedepth', 'time_total',
                       'n_chains', 'n_iter_sampling', 'max_rhat',
                       'min_ess_bulk', 'min_ess_tail')])
  
  return(res)
}


# Fit one dataset --------------------------------------------------------------
process_one <- function(d, symm) {
  
  assay <- d$pa
  meta <- d$meta
  is_case <- meta$group == 'case'
  
  taxon_info <- tibble(taxon = colnames(assay),
                       n_pres_ctl = colSums(assay[!is_case, , drop = FALSE]),
                       n_pres_cse = colSums(assay[is_case, , drop = FALSE]),
                       n_ctl = sum(!is_case),
                       n_cse = sum(is_case)) |>
    left_join(d$truth |> select(taxon, alpha_taxon = alpha, true_beta),
              by = 'taxon')
  
  message(sprintf('[%s] n = %d, p = %d', d$id, d$n, ncol(assay)))
  
  t0 <- proc.time()[['elapsed']]
  o <- try(run_dipper(assay, meta, symm = symm), silent = TRUE)
  secs <- proc.time()[['elapsed']] - t0
  ok <- !inherits(o, 'try-error')
  
  method_name <- ifelse(symm, 'DiPPER-Symm', 'DiPPER')
  fits <- tibble(method = method_name,
                 ok = ok,
                 secs = secs,
                 error = if (ok) NA_character_
                 else conditionMessage(attr(o, 'condition')))
  
  if (!ok){
    message('FAILED (', d$id, '): ', fits$error)
    return(NULL)}
  
  fits <- bind_cols(fits, prior_pars(o$fit), dipper_diag(o$fit))
  
  res <- o$res |>
    left_join(taxon_info, by = 'taxon') |>
    mutate(method = method_name,
           sim_id = d$id) |>
    relocate(method, sim_id, taxon, est, q)
  
  out <- list(id = d$id,
              data_id = d$data_id,
              n = d$n,
              p = d$p,
              rep = d$rep,
              res = res,
              fits = fits,
              session = list(prob = ci_prob,
                             symmetric = symm,
                             dipper = as.character(packageVersion('DiPPER')),
                             r = R.version.string,
                             time = Sys.time()))
  
  return(out)
}


# Run --------------------------------------------------------------------------
sim <- readRDS(data_file)

task_grid <- expand_grid(data_id = sim$settings$templates,
                         n = sim$settings$ns,
                         block = seq_len(blocks))

args <- commandArgs(TRUE)
task <- as.integer(Sys.getenv('SLURM_ARRAY_TASK_ID', unset = args[1]))

if (is.na(task)){
  stop('no task id given, pass one as an argument or set SLURM_ARRAY_TASK_ID')}
stopifnot(task >= 1, task <= nrow(task_grid))

job <- task_grid[task, ]
rep_block <- which(cut(seq_len(sim$settings$reps), blocks,
                       labels = FALSE) == job$block)

sim_data <- sim$sim_data
sim_data <- sim_data[map_lgl(sim_data,
                             ~ .x$data_id == job$data_id &
                               .x$n == job$n &
                               .x$rep %in% rep_block)]
stopifnot(length(sim_data) > 0)

message(sprintf('task %d: %s, n = %d, reps %d-%d, %d datasets',
                task, job$data_id, job$n, min(rep_block), max(rep_block),
                length(sim_data)))

fits <- vector(mode = 'list', length = length(sim_data))

for (i in seq_along(sim_data)) {
  
  d <- sim_data[[i]]
  
  r <- try(process_one(d, symm = symm), silent = TRUE)
  
  if (inherits(r, 'try-error')){
    message('DATASET FAILED (', d$id, '): ',
            conditionMessage(attr(r, 'condition')))
  } else {
    fits[[i]] <- r
  }
}

fits <- fits[!map_lgl(fits, is.null)]
if (!length(fits)) stop('task ', task, ': no dataset produced results')

fits <- set_names(fits, map_chr(fits, 'id'))

saveRDS(fits, file.path(out_dir,
                        sprintf('%s_n%d_b%d.rds', job$data_id, job$n,
                                job$block)))

message('task ', task, ' done: ', length(fits), '/', length(sim_data),
        ' datasets')