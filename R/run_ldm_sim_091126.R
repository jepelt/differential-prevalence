library(tidyverse)
library(LDM)

data_file <- 'data_sim_091126.rds'
out_file <- 'res_ldm_091126.rds'
workers <- 7

n_rarefy <- 0


# LDM --------------------------------------------------------------------------
run_ldm <- function(assay, meta, n_rarefy = 0) {
  
  nm <- 'ldm_otu_table'
  assign(nm, as.data.frame(assay), envir = globalenv())
  on.exit(rm(list = nm, envir = globalenv()), add = TRUE)
  
  obj <- LDM::ldm(as.formula(paste(nm, '~ group')),
                  data = as.data.frame(meta),
                  comp.anal = FALSE,
                  binary = TRUE,
                  n.rarefy = n_rarefy,
                  verbose = FALSE,
                  n.cores = 1)
  
  # beta has one row per coefficient, named either groupcase or groupcontrol
  # depending on which level LDM contrasts against, so the sign of the effect
  # has to follow the name.
  stopifnot(nrow(obj$beta) == 1)
  cf_name <- rownames(obj$beta)
  stopifnot(cf_name %in% c('groupcase', 'groupcontrol'))
  dir <- if (cf_name == 'groupcontrol') -1 else 1
  
  taxa <- names(obj$q.otu.pa)
  stopifnot(length(taxa) == ncol(obj$beta))
  stopifnot(length(taxa) == length(obj$p.otu.pa))
  if (!is.null(colnames(obj$beta))){
    stopifnot(identical(colnames(obj$beta), taxa))}
  
  res <- tibble(taxon = taxa,
                est = dir * as.numeric(obj$beta[1, ]),
                p = as.numeric(obj$p.otu.pa),
                q = as.numeric(obj$q.otu.pa),
                q_bh = p.adjust(as.numeric(obj$p.otu.pa), method = 'BH'),
                lwr = NA_real_,
                upr = NA_real_,
                p_global = as.numeric(obj$p.global.pa[1]),
                method = 'LDM')
  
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
  fit <- try(run_ldm(assay, meta, n_rarefy = n_rarefy), silent = TRUE)
  secs <- proc.time()[['elapsed']] - t0
  ok <- !inherits(fit, 'try-error')
  
  fits <- tibble(method = 'LDM',
                 ok = ok,
                 secs = secs,
                 error = if (ok) NA_character_
                 else conditionMessage(attr(fit, 'condition')))
  
  if (!ok){
    message('FAILED (', d$id, '): ', fits$error)
    return(NULL)}
  
  res <- taxon_info |>
    left_join(fit, by = 'taxon') |>
    mutate(prev_diff = n_pres_cse / n_cse - n_pres_ctl / n_ctl,
           sign_agree = if_else(prev_diff == 0, NA,
                                sign(est) == sign(prev_diff)),
           method = 'LDM',
           sim_id = d$id) |>
    relocate(method, sim_id, taxon, est, p, q)
  
  out <- list(id = d$id,
              data_id = d$data_id,
              n = d$n,
              p = d$p,
              rep = d$rep,
              p_global = fit$p_global[1],
              sign_agree = mean(res$sign_agree, na.rm = TRUE),
              n_tied = sum(res$prev_diff == 0, na.rm = TRUE),
              res = res,
              fits = fits,
              session = list(n_rarefy = n_rarefy,
                             ldm = as.character(packageVersion('LDM')),
                             r = R.version.string,
                             time = Sys.time()))
  
  return(out)
}


# Run --------------------------------------------------------------------------
sim <- readRDS(data_file)
sim_data <- sim$sim_data

sim_data <- sim_data[order(map_dbl(sim_data, 'n'))]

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
           con = paste0('session_info_ldm_', date, '.txt'))