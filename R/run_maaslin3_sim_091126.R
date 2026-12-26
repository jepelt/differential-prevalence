library(tidyverse)
library(maaslin3)

data_file <- 'data_sim_091126.rds'
out_file <- 'res_maaslin3_091126.rds'
workers <- 7

ci_prob <- 0.90


# MaAsLin3 ---------------------------------------------------------------------
run_maaslin3 <- function(assay, meta, prob = ci_prob) {
  
  meta <- meta |> mutate(g = group)
  
  out <- tempfile(pattern = 'maaslin3_')
  on.exit(unlink(out, recursive = TRUE), add = TRUE)
  
  obj <- maaslin3::maaslin3(input_data = as.data.frame(assay),
                            input_metadata = meta,
                            formula = '~ g',
                            output = out,
                            min_prevalence = 0,
                            min_abundance = 0,
                            min_variance = 0,
                            evaluate_only = 'prevalence',
                            warn_prevalence = FALSE,
                            plot_associations = FALSE,
                            plot_summary_plot = FALSE,
                            cores = 1,
                            verbosity = 'ERROR')
  
  z <- qnorm(1 - (1 - prob) / 2)
  
  # q is recomputed with BH rather than taken from qval_individual, so that the
  # adjustment runs over the same taxa for every method.
  res <- obj$fit_data_prevalence$results |>
    as_tibble() |>
    filter(metadata == 'g', value == 'case') |>
    mutate(est = coef,
           p = pval_individual,
           q = p.adjust(pval_individual, method = 'BH'),
           lwr = coef - z * stderr,
           upr = coef + z * stderr,
           method = 'MaAsLin3-DP') |>
    select(taxon = feature, est, p, q, lwr, upr, method, any_of('error'))
  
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
  fit <- try(run_maaslin3(assay, meta), silent = TRUE)
  secs <- proc.time()[['elapsed']] - t0
  ok <- !inherits(fit, 'try-error')
  
  fits <- tibble(method = 'MaAsLin3-DP',
                 ok = ok,
                 secs = secs,
                 error = if (ok) NA_character_
                 else conditionMessage(attr(fit, 'condition')))
  
  if (!ok){
    message('FAILED (', d$id, '): ', fits$error)
    return(NULL)}
  
  # MaAsLin3 drops a taxon whose model does not converge. Thus, the join is left
  # from taxon_info and a dropped taxon stays as a row with missing estimates.
  res <- taxon_info |>
    left_join(fit, by = 'taxon') |>
    mutate(method = 'MaAsLin3-DP',
           sim_id = d$id) |>
    relocate(method, sim_id, taxon, est, p, q)
  
  out <- list(id = d$id,
              data_id = d$data_id,
              n = d$n,
              p = d$p,
              rep = d$rep,
              n_na = sum(is.na(res$est)),
              res = res,
              fits = fits,
              session = list(prob = ci_prob,
                             maaslin3 = as.character(packageVersion('maaslin3')),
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
           con = paste0('session_info_maaslin3_', date, '.txt'))