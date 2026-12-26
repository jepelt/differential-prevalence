library(tidyverse)

data_file <- 'data_sim_091126.rds'
out_file <- 'res_firth_091126.rds'
workers <- 7

ci_prob <- 0.90


# Firth logistic regression ----------------------------------------------------
dpa_firth <- function(y, x, coef_name, ci_alpha) {
  
  d <- as.data.frame(x[, setdiff(colnames(x), '(Intercept)'), drop = FALSE])
  d$y <- y
  
  m <- logistf::logistf(y ~ ., data = d, alpha = ci_alpha,
                        control = logistf::logistf.control(maxit = 1000))
  
  i <- match(coef_name, names(m$coefficients))
  if(is.na(i)){stop('Coef does not exist')}
  
  results <- c(m$coefficients[i],
               m$prob[i],
               m$ci.lower[i],
               m$ci.upper[i])
  
  return(results)
}

run_firth <- function(assay, meta, fm = ~ group, target_level = 'case',
                      prob = ci_prob) {
  
  pa_case <- assay[meta$group == 'case', , drop = FALSE]
  pa_control <- assay[meta$group == 'control', , drop = FALSE]
  is_edge <- colMeans(pa_case) %in% c(0, 1) | colMeans(pa_control) %in% c(0, 1)
  
  X <- model.matrix(fm, meta)
  coef_name <- paste0('group', target_level)
  stopifnot(coef_name %in% colnames(X))
  
  fit <- t(apply(assay, 2, dpa_firth, x = X, coef_name = coef_name,
                 ci_alpha = 1 - prob))
  
  res <- tibble(taxon = colnames(assay),
                est = fit[, 1],
                p = fit[, 2],
                lwr = fit[, 3],
                upr = fit[, 4],
                is_edge = is_edge) |>
    mutate(q = p.adjust(p, method = 'BH'),
           method = 'Firth') |>
    select(taxon, est, p, q, lwr, upr, method, is_edge)
  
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
  fit <- try(run_firth(assay, meta), silent = TRUE)
  secs <- proc.time()[['elapsed']] - t0
  ok <- !inherits(fit, 'try-error')
  
  fits <- tibble(method = 'Firth',
                 ok = ok,
                 secs = secs,
                 error = if (ok) NA_character_
                 else conditionMessage(attr(fit, 'condition')))
  
  if (!ok){
    message('FAILED (', d$id, '): ', fits$error)
    return(NULL)}
  
  res <- taxon_info |>
    left_join(fit, by = 'taxon') |>
    mutate(method = 'Firth',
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
                             logistf = as.character(packageVersion('logistf')),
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
           con = paste0('session_info_firth_', date, '.txt'))