library(tidyverse)
library(lme4)
library(maaslin3)

alpha     <- 0.10
data_file <- "data_vatanen_071226.rds"
save_file <- "res_dpa_other_vatanen_231226.rds"
max_b     <- 50  # |log odds| beyond which a bound is reported as infinite


# Data -------------------------------------------------------------------------
d    <- readRDS(data_file)
pa   <- d$pa_filtered
meta <- d$meta

stopifnot(identical(rownames(meta), colnames(pa)))

md <- meta |>
  transmute(subject_id  = factor(subject_id),
            country     = factor(country, levels = c("FIN", "RUS")),
            country_num = as.numeric(factor(country, levels = c("FIN", "RUS"))) - 1,
            age_z       = as.numeric(scale(infant_age)),
            gender      = factor(gender),
            reads_z     = as.numeric(scale(log10(number_reads))))

ctrl <- glmerControl(optimizer = "bobyqa",
                     optCtrl   = list(maxfun = 2e5))

f_full <- y ~ country + age_z + gender + reads_z + (1 | subject_id)
f_null <- y ~           age_z + gender + reads_z + (1 | subject_id)
f_off  <- y ~           age_z + gender + reads_z + (1 | subject_id) +
  offset(b_fixed * country_num)

taxa   <- rownames(pa)
n_taxa <- length(taxa)


# Function to run one taxon for LRT & Wald -------------------------------------
# Warnings are muffled rather than treated as failures. A singular fit, which
# is what glmer reports when the random effect SD is at the boundary, is a
# result of interest here and must not be discarded.

fit_taxon <- function(y) {
  dat   <- md
  dat$y <- as.integer(y)
  
  out <- list(est = NA_real_, se = NA_real_, p_wald = NA_real_,
              p_lrt = NA_real_, sigma = NA_real_, singular = NA,
              converged = NA, ok = FALSE)
  
  fit_quiet <- function(f) {
    tryCatch(withCallingHandlers(
      glmer(f, data = dat, family = binomial, control = ctrl),
      warning = function(w) invokeRestart("muffleWarning")),
      error = function(e) NULL)
  }
  
  m1 <- fit_quiet(f_full)
  if (is.null(m1)) return(out)
  m0 <- fit_quiet(f_null)
  
  cf <- summary(m1)$coefficients
  out$est       <- cf["countryRUS", "Estimate"]
  out$se        <- cf["countryRUS", "Std. Error"]
  out$p_wald    <- cf["countryRUS", "Pr(>|z|)"]
  out$sigma     <- as.data.frame(VarCorr(m1))$sdcor[1]
  out$singular  <- isSingular(m1)
  out$converged <- is.null(m1@optinfo$conv$lme4$messages)
  
  if (!is.null(m0)) out$p_lrt <- anova(m0, m1)$`Pr(>Chisq)`[2]
  
  out$ok <- TRUE
  out
}


# Fit GLMM models (Wald and LRT) -----------------------------------------------
fits <- vector("list", n_taxa)
names(fits) <- taxa

for (i in seq_len(n_taxa)) {
  fits[[i]] <- fit_taxon(pa[i, ])
  if (i %% 10 == 0) cat("fitted", i, "of", n_taxa, "\n")
}

res <- tibble(taxon     = taxa,
              est_g     = map_dbl(fits, "est"),
              se_g      = map_dbl(fits, "se"),
              p_wald    = map_dbl(fits, "p_wald"),
              p_lrt     = map_dbl(fits, "p_lrt"),
              sigma     = map_dbl(fits, "sigma"),
              singular  = map_lgl(fits, "singular"),
              converged = map_lgl(fits, "converged"),
              ok        = map_lgl(fits, "ok")) |>
  mutate(q_wald = p.adjust(p_wald, method = "BH", n = n_taxa),
         q_lrt  = p.adjust(p_lrt,  method = "BH", n = n_taxa))

cat("\n--- failed:", sum(!res$ok),
    "| singular:", sum(res$singular, na.rm = TRUE),
    "| sigma > 5:", sum(res$sigma > 5, na.rm = TRUE),
    "| Wald:", sum(res$q_wald < alpha, na.rm = TRUE),
    "| LRT:", sum(res$q_lrt < alpha, na.rm = TRUE),
    "| max |est|:", round(max(abs(res$est_g), na.rm = TRUE), 1), "---\n")


# FCR-adjusted levels ----------------------------------------------------------
# With R of n_taxa parameters selected, intervals are built at level
# 1 - alpha * R / n_taxa.

lev_wald <- 1 - alpha * max(sum(res$q_wald < alpha, na.rm = TRUE), 1) / n_taxa
lev_lrt  <- 1 - alpha * max(sum(res$q_lrt  < alpha, na.rm = TRUE), 1) / n_taxa

cat("FCR levels: Wald", round(lev_wald, 4), "| LRT", round(lev_lrt, 4), "\n")

z   <- qnorm(1 - (1 - lev_wald) / 2)
res <- res |> mutate(lwr_g = est_g - z * se_g,
                     upr_g = est_g + z * se_g)


# LRT CIs for Figure 7 (by inverting the likelihood ratio) ---------------------
ll_at <- function(dat, b) {
  dat$b_fixed <- b
  fit <- tryCatch(suppressMessages(suppressWarnings(
    glmer(f_off, data = dat, family = binomial, control = ctrl))),
    error = function(e) NULL)
  if (is.null(fit)) return(NA_real_)
  as.numeric(logLik(fit))
}

lrt_ci <- function(y, est, se, level) {
  if (!is.finite(est)) return(c(NA_real_, NA_real_))
  
  dat   <- md
  dat$y <- as.integer(y)
  z2    <- qnorm(1 - (1 - level) / 2)^2
  
  ll_hat <- ll_at(dat, est)
  if (!is.finite(ll_hat)) return(c(NA_real_, NA_real_))
  
  # Positive where b lies outside the interval.
  g <- function(b) {
    l <- ll_at(dat, b)
    if (!is.finite(l)) return(NA_real_)
    2 * (ll_hat - l) - z2
  }
  
  one_side <- function(dir) {
    step <- max(se, 0.1, na.rm = TRUE) * 2
    lo   <- est
    hi   <- est + dir * step
    for (k in 1:12) {
      gh <- g(hi)
      if (is.finite(gh) && gh > 0) {
        r <- tryCatch(uniroot(g, c(min(lo, hi), max(lo, hi)), tol = 1e-3),
                      error = function(e) NULL)
        return(if (is.null(r)) NA_real_ else r$root)
      }
      lo   <- hi
      hi   <- hi + dir * step
      step <- step * 1.6
      if (abs(hi) > max_b) return(dir * Inf)
    }
    dir * Inf
  }
  
  c(one_side(-1), one_side(+1))
}

cis <- matrix(NA_real_, nrow = n_taxa, ncol = 2)
for (i in seq_len(n_taxa)) {
  cis[i, ] <- lrt_ci(pa[i, ], res$est_g[i], res$se_g[i], lev_lrt)
  if (i %% 10 == 0) cat("intervals", i, "of", n_taxa, "\n")
}

res <- res |> mutate(lwr_lrt = cis[, 1], upr_lrt = cis[, 2])

cat("\n--- infinite bounds:",
    sum(!is.finite(res$lwr_lrt) | !is.finite(res$upr_lrt), na.rm = TRUE),
    "| intervals failed:", sum(is.na(res$lwr_lrt)), "---\n")


# MaAsLin3-DP ------------------------------------------------------------------
fit_maaslin3 <- maaslin3(
  input_data        = as.data.frame(pa),
  input_metadata    = meta,
  formula           = "~ country + infant_age + gender + number_reads + (1 | subject_id)",
  output            = tempfile("maaslin3_"),
  min_prevalence    = 0,
  min_abundance     = 0,
  min_variance      = 0,
  evaluate_only     = "prevalence",
  warn_prevalence   = FALSE,
  plot_associations = FALSE,
  plot_summary_plot = FALSE,
  cores             = 1,
  verbosity         = "ERROR")

raw_m3 <- fit_maaslin3$fit_data_prevalence$results |>
  as_tibble() |>
  filter(metadata == "country", value == "RUS")

# BH over all taxa, so that the denominator matches the glmer methods.
res_m3 <- tibble(taxon = taxa) |>
  left_join(raw_m3 |> transmute(taxon    = feature,
                                est_m3   = coef,
                                se_m3    = stderr,
                                p_m3     = pval_individual,
                                error_m3 = error),
            by = "taxon") |>
  mutate(q_m3 = p.adjust(p_m3, method = "BH", n = n_taxa))

lev_m3 <- 1 - alpha * max(sum(res_m3$q_m3 < alpha, na.rm = TRUE), 1) / n_taxa
z_m3   <- qnorm(1 - (1 - lev_m3) / 2)

res_m3 <- res_m3 |>
  mutate(lwr_m3 = est_m3 - z_m3 * se_m3,
         upr_m3 = est_m3 + z_m3 * se_m3)

cat("\n--- MaAsLin3 matched", sum(!is.na(res_m3$est_m3)), "of", n_taxa,
    "taxa | findings:", sum(res_m3$q_m3 < alpha, na.rm = TRUE),
    "| FCR level:", round(lev_m3, 4), "---\n")

miss <- res_m3$taxon[is.na(res_m3$est_m3)]
if (length(miss)) {
  cat("taxa missing from the MaAsLin3 output:\n")
  print(head(miss, 10))
}


# Save -------------------------------------------------------------------------
res_other <- res |>
  select(taxon, est_g, se_g, lwr_g, upr_g, p_wald, q_wald,
         p_lrt, q_lrt, lwr_lrt, upr_lrt, sigma, singular, converged, ok) |>
  left_join(res_m3, by = "taxon")

saveRDS(res_other, file = save_file)

print(sessionInfo())