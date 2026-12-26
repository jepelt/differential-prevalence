library(tidyverse)

data_file <- 'data_sim_091126.rds'
out_file <- 'res_lrt_091126.rds'
workers <- 7


# Likelihood ratio test logistic regression ------------------------------------
dpa_lrt <- function(y, x) {
  
  x0 <- if (ncol(x) > 2){x[, -2]} else {matrix(rep(1, length(y)), ncol = 1)}
  
  warn_msg_0 <- warn_msg_1 <- 'None'
  
  m0 <- withCallingHandlers(
    expr = fastglm::fastglm(x0, y, family = binomial()),
    warning = function(w) {
      warn_msg_0 <<- w$message
      invokeRestart('muffleWarning')
    }
  )
  
  m1 <- withCallingHandlers(
    expr = fastglm::fastglm(x, y, family = binomial()),
    warning = function(w) {
      warn_msg_1 <<- w$message
      invokeRestart('muffleWarning')
    }
  )
  
  l0 <- as.numeric(logLik(m0))
  l1 <- as.numeric(logLik(m1))
  
  cf <- coef(summary(m1))
  est <- as.numeric(cf['groupcase', 1])
  
  return(list(l0 = l0, l1 = l1, est = est, w0 = warn_msg_0, w1 = warn_msg_1))
}

run_lrt <- function(assay, meta, fm = ~ group) {
  
  pa_case <- assay[meta$group == 'case', , drop = FALSE]
  pa_control <- assay[meta$group == 'control', , drop = FALSE]
  is_edge <- colMeans(pa_case) %in% c(0, 1) | colMeans(pa_control) %in% c(0, 1)
  
  X <- model.matrix(fm, meta)
  
  res <- apply(assay, 2, dpa_lrt, x = X) |>
    bind_rows(.id = 'taxon') |>
    mutate(is_edge = is_edge,
           l = 2 * (l1 - l0),
           p = pchisq(l, df = 1, lower.tail = FALSE),
           q = p.adjust(p, method = 'BH'),
           lwr = NA_real_,
           upr = NA_real_,
           method = 'LRT') |>
    select(taxon, est, p, q, lwr, upr, method, l, w0, w1, is_edge)
  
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
  fit <- try(run_lrt(assay, meta), silent = TRUE)
  secs <- proc.time()[['elapsed']] - t0
  ok <- !inherits(fit, 'try-error')
  
  fits <- tibble(method = 'LRT',
                 ok = ok,
                 secs = secs,
                 error = if (ok) NA_character_
                 else conditionMessage(attr(fit, 'condition')))
  
  if (!ok){
    message('FAILED (', d$id, '): ', fits$error)
    return(NULL)}
  
  res <- taxon_info |>
    left_join(fit, by = 'taxon') |>
    mutate(method = 'LRT',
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
              session = list(fastglm = as.character(packageVersion('fastglm')),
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
           con = paste0('session_info_lrt_', date, '.txt'))