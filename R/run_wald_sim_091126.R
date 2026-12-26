library(tidyverse)

data_file <- 'data_sim_091126.rds'
out_file <- 'res_wald_091126.rds'
workers <- 7

ci_prob <- 0.90


# Wald logistic regression -----------------------------------------------------
dpa_wald <- function(y, x) {
  
  warn_msg <- 'None'
  m1 <- withCallingHandlers(
    expr = fastglm::fastglm(x, y, family = binomial()),
    warning = function(w) {
      warn_msg <<- w$message
      invokeRestart('muffleWarning')
    }
  )
  
  cf <- coef(summary(m1))
  est <- as.numeric(cf['groupcase', 1])
  se <- as.numeric(cf['groupcase', 2])
  p_wald <- as.numeric(cf['groupcase', 4])
  
  return(list(est = est, se = se, p_wald = p_wald, w = warn_msg))
}

run_wald <- function(assay, meta, fm = ~ group, prob = ci_prob) {
  
  pa_case <- assay[meta$group == 'case', , drop = FALSE]
  pa_control <- assay[meta$group == 'control', , drop = FALSE]
  is_edge <- colMeans(pa_case) %in% c(0, 1) | colMeans(pa_control) %in% c(0, 1)
  
  X <- model.matrix(fm, meta)
  z <- qnorm(1 - (1 - prob) / 2)
  
  res <- apply(assay, 2, dpa_wald, x = X) |>
    bind_rows(.id = 'taxon') |>
    mutate(is_edge = is_edge,
           p = p_wald,
           q = p.adjust(p_wald, method = 'BH'),
           lwr = est - z * se,
           upr = est + z * se,
           method = 'Wald') |>
    select(taxon, est, se, p, q, lwr, upr, method, w, is_edge)
  
  return(res)
}


# Fit one dataset --------------------------------------------------------------
process_one <- function(d) {
  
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
  
  t0 <- proc.time()[['elapsed']]
  fit <- try(run_wald(assay, meta), silent = TRUE)
  secs <- proc.time()[['elapsed']] - t0
  ok <- !inherits(fit, 'try-error')
  
  fits <- tibble(method = 'Wald',
                 ok = ok,
                 secs = secs,
                 error = if (ok) NA_character_
                 else conditionMessage(attr(fit, 'condition')))
  
  if (!ok){
    message('FAILED (', d$id, '): ', fits$error)
    return(NULL)}
  
  res <- taxon_info |>
    left_join(fit, by = 'taxon') |>
    mutate(method = 'Wald',
           sim_id = d$id) |>
    relocate(method, sim_id, taxon, est, p, q)
  
  out <- list(id = d$id,
              data_id = d$data_id,
              n = d$n,
              p = d$p,
              rep = d$rep,
              n_edge = sum(fit$is_edge),
              res = res,
              fits = fits,
              session = list(prob = ci_prob,
                             fastglm = as.character(packageVersion('fastglm')),
                             r = R.version.string,
                             time = Sys.time()))
  
  return(out)
}


# Run --------------------------------------------------------------------------
sim <- readRDS(data_file)
sim_data <- sim$sim_data

message(length(sim_data), ' datasets')

future::plan(future::multisession, workers = workers)

fits <- furrr::future_map(sim_data, process_one,
                          .options = furrr::furrr_options(seed = 1),
                          .progress = TRUE)

future::plan(future::sequential)

fits <- fits[!map_lgl(fits, is.null)]
message(length(fits), '/', length(sim_data), ' datasets done')

saveRDS(fits, out_file)


# Session info -----------------------------------------------------------------
date <- format(Sys.Date(), '%d%m%y')
writeLines(capture.output(sessionInfo()),
           con = paste0('session_info_wald_', date, '.txt'))