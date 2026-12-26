library(tidyverse)

# The ground truth effects (intercept and differential prevalence) are based on
# the results of running the Firth method on the template datasets. The ground
# truth is the Firth's estimate for those taxa whose B-H adjutsed
# p-value < 0.30. The  somewhat loose threshold is a compromise for including
# also some small true effects while accpting that some true null effect will
# be included.

# Three original datasets (from which the templates are build) are chosen to
# present three different effect size scenarios:
# - goodrich (obesity), small sparse effects
# - Yachida (CRC), medium, somewhat biased effects
# - JieZ (ACVD), large effects
templates <- c("original_16s_ob_goodrich_OB",
               "original_sg_YachidaS_2019_CRC",
               "original_sg_JieZ_2017")

ns <- c(40, 100, 300) # Sample zizes in for simulated datasets
reps <- 50 # Number of datasets per template * n
q_lim <- 0.30 # Threshold for setting an effect as non-zero

# Only taxa with at least 5 presence and absence values are included in the
# simulated datasets (and the same filtering is applied to the template data)
min_present <- 5 
min_absent <- 5

# The correlation matrix for generating the simulated data is
# cor_keep * C + (1 - cor_keep) * I, C is the observed correlation matrix of
# a template dataset
cor_keep <- 0.95

out_file <- 'data_sim_091126.rds'
seed <- 1


# Functions to run Firth logistic regression in template data ------------------
dpa_firth <- function(y, x, coef_name) {
  
  d <- as.data.frame(x[, setdiff(colnames(x), "(Intercept)"), drop = FALSE])
  d$y <- y
  
  m <- logistf::logistf(y ~ ., data = d, alpha = 0.10,
                        control = logistf::logistf.control(maxit = 1000))
  
  i <- match(coef_name, names(m$coefficients))
  if(is.na(i)){stop('Coef does not exist')}
  
  j <- match("(Intercept)", names(m$coefficients))
  
  results <- c(m$coefficients[i],
               m$prob[i],
               m$ci.lower[i],
               m$ci.upper[i],
               m$coefficients[j])
  
  return(results)
}

run_firth <- function(assay, meta, fm = ~ group, target_level = "case") {
  
  X <- model.matrix(fm, meta)
  coef_name <- paste0("group", target_level)
  stopifnot(coef_name %in% colnames(X))
  
  fit <- t(apply(assay, 2, dpa_firth, x = X, coef_name = coef_name))
  
  res <- tibble(taxon = colnames(assay),
                est = fit[, 1],
                p = fit[, 2],
                lwr = fit[, 3],
                upr = fit[, 4],
                alpha0 = fit[, 5]) |>
    mutate(q = p.adjust(p, method = "BH"))
  
  return(res)
}



# Estimating taxon-taxon correlations ------------------------------------------

# Center data by group before correlation estimation
center_by_group <- function(assay, group) {
  
  res <- assay
  for (g in unique(group)) {
    i <- group == g
    res[i, ] <- sweep(assay[i, , drop = FALSE], 2,
                      colMeans(assay[i, , drop = FALSE]))
  }
  
  return(res)
}

# Estimated correlations (Cholesky factors):
# cor_keep * r_obs + (1 - cor_keep) * I
template_chol <- function(resid, cor_keep) {
  
  r <- suppressWarnings(cor(resid))
  r[!is.finite(r)] <- 0
  diag(r) <- 1
  
  r <- cor_keep * r + (1 - cor_keep) * diag(ncol(r))
  
  return(chol(r))
}



# Create templates -------------------------------------------------------------
load("data_090625.rds")
load("meta_090625.rds")

# Function to build a template from an original dataset 
build_template <- function(data_id, min_present, min_absent, cor_keep, q_lim) {
  
  i <- which(metas$data_id == data_id)[1]
  if (is.na(i)) stop("template not found: ", data_id)
  
  tse <- tses[[i]]
  
  meta <- SummarizedExperiment::colData(tse) |>
    as.data.frame() |>
    mutate(group = factor(group, levels = c("control", "case")),
           log_reads = as.numeric(scale(log10(reads), scale = FALSE)))
  
  # Prepare template assay
  assay <- t(SummarizedExperiment::assay(tse, "pa"))
  n_pres <- colSums(assay == 1)
  keep <- n_pres >= min_present & (nrow(assay) - n_pres) >= min_absent
  n_all <- ncol(assay)
  assay <- assay[, keep, drop = FALSE]
  if (!ncol(assay)) stop("filter removed every taxon from ", data_id)
  
  # Fit Firth to estimate alpha (intercept) and beta for each taxon
  fit <- run_firth(assay, meta, fm = ~ group + log_reads)
  
  # P/A assay centered by group 
  resid <- center_by_group(assay, as.character(meta$group))
  
  res <- list(
    data_id = data_id,
    taxa = colnames(assay),
    alphas = fit$alpha0,
    betas = if_else(!is.na(fit$q) & fit$q < q_lim, fit$est, 0),
    chol_r = template_chol(resid, cor_keep),
    n_template = nrow(assay),
    p_available = n_all,
    p_kept = ncol(assay),
    min_present = min_present,
    min_absent = min_absent,
    q_lim = q_lim,
    cor_keep = cor_keep
  )
  
  return(res)
}


# Build templates
set.seed(seed)
template_data <- map(templates, build_template,
                     min_present = min_present,
                     min_absent = min_absent,
                     cor_keep = cor_keep,
                     q_lim = q_lim) |>
  set_names(templates)

template_index <- map_dfr(template_data, function(t)
  tibble(data_id = t$data_id,
         n_template = t$n_template,
         p_available = t$p_available,
         p_kept = t$p_kept,
         n_nonnull = sum(t$betas != 0),
         pi_0 = mean(t$betas == 0),
         med_abs_beta = median(abs(t$betas[t$betas != 0])),
         max_abs_beta = max(abs(t$betas))))

print(template_index)


# Simulate data ----------------------------------------------------------------
logit <- function(p) log(p / (1 - p))
inv_logit <- function(x) exp(x) / (1 + exp(x))

# Function to simulate one dataset
simulate_one <- function(tmpl, n, rep_id, min_present, min_absent) {
  
  p <- length(tmpl$betas)
  taxa <- tmpl$taxa
  samples <- paste0("sample_", seq_len(n))
  
  meta <- data.frame(group_n = sample(0:1, size = n, replace = TRUE),
                     row.names = samples)
  meta$group <- factor(ifelse(meta$group_n == 1, "case", "control"),
                       levels = c("control", "case"))
  
  # Probability of presence for each taxon (based on Firth fit)
  pr_presence <-
    inv_logit(outer(rep(1, n), tmpl$alphas) + outer(meta$group_n, tmpl$betas))
  
  # Gaussian copula:
  z <- matrix(rnorm(n * p), n, p) # First draw the normal noise
  z <- z %*% tmpl$chol_r # Multiply by Cholesky factor to induce correlations
  
  # Create the presence/absence matrix
  pa <- matrix(as.integer(z > qnorm(1 - pr_presence)),
               n,
               p,
               dimnames = list(samples, taxa))
  
  truth <- tibble(taxon = taxa,
                  alpha = tmpl$alphas,
                  true_beta = tmpl$betas)
  
  # Filter P/A data
  n_pres <- colSums(pa)
  keep <- n_pres >= min_present & (n - n_pres) >= min_absent
  
  res <- list(
    id        = sprintf("%s_n%d_rep%02d", tmpl$data_id, n, rep_id),
    data_id   = tmpl$data_id,
    n         = n,
    p         = sum(keep),
    rep       = rep_id,
    pa        = pa[, keep, drop = FALSE],
    meta      = meta,
    truth     = truth[keep, ]
  )
  
  return(res)
}

# Grid for to-be-simulated datasets
grid <- expand_grid(data_id = templates,
                    n = ns,
                    rep_id = seq_len(reps)) |>
  mutate(key = as.integer(factor(paste(data_id, n, rep_id))))

# Create simulated datasets
sim_data <- vector(mode = "list", length = nrow(grid))
for(i in seq_len(nrow(grid))) {
  g <- grid[i, ]
  set.seed(seed + g$key)
  sim_data[[i]] <- simulate_one(template_data[[g$data_id]],
                                g$n,
                                g$rep_id,
                                min_present = min_present,
                                min_absent = min_absent)
}
sim_data <- set_names(sim_data, map_chr(sim_data, "id"))


# Save -------------------------------------------------------------------------
saveRDS(
  list(
    sim_data = sim_data,
    templates = template_data,
    template_index = template_index,
    settings = list(templates = templates,
                    ns = ns,
                    reps = reps,
                    min_present = min_present,
                    min_absent = min_absent,
                    q_lim = q_lim,
                    cor_keep = cor_keep,
                    base_seed = seed)
  ),
  out_file
)