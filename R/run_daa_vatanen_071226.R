library(tidyverse)
library(lmerTest)
library(LinDA)

d <- readRDS("data_vatanen_071226.rds")

meta_z <- d$meta |>
  mutate(age_z = as.numeric(scale(infant_age)))


# Run MaAsLin2 on Vatanen's data -----------------------------------------------
# Prepare  abundance data
replace_zeros <- function(y) {replace(y, y == 0, min(y[y > 0]) / 2)}

ra_0 <- t(d$ra_filtered)
ra_pos <- apply(ra_0, 2, replace_zeros)
log_ra <- log2(ra_pos)


# Function to run longitudinal MaAsLin2 for one taxon
run_maaslin2_long <- function(meta, abundances, taxon) {
  
  dat   <- meta
  dat$y <- abundances[, taxon]
  
  ctrl <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
  m <- tryCatch(suppressMessages(suppressWarnings(
    lmerTest::lmer(y ~ country + age_z + gender + (1 | subject_id),
                   data = dat, control = ctrl))),
    error = function(e) NULL)
  
  if (is.null(m)) {
    return(tibble(taxon = taxon, est = NA_real_, se = NA_real_, df = NA_real_,
                  p = NA_real_, sigma = NA_real_, singular = NA))
  }
  
  s <- summary(m)$coefficients
  
  tibble(taxon    = taxon,
         est      = s["countryRUS", "Estimate"],
         se       = s["countryRUS", "Std. Error"],
         df       = s["countryRUS", "df"],
         p        = s["countryRUS", "Pr(>|t|)"],
         sigma    = sqrt(VarCorr(m)$subject_id[1, 1]),
         singular = isSingular(m))
}

# Run MaAsLin2
res_maaslin2_0 <- map_dfr(colnames(log_ra), 
                          ~ run_maaslin2_long(meta = meta_z,
                                              abundances = log_ra,
                                              taxon = .))

res_maaslin2 <- res_maaslin2_0 |>
  mutate(q      = p.adjust(p, method = "BH"),
         lwr    = est - qt(0.95, df) * se,
         upr    = est + qt(0.95, df) * se,
         method = "MaAsLin2-LMM")

saveRDS(res_maaslin2, "res_maaslin2_vatanen_071226.rds")



# Run LinDA on Vatanen's data --------------------------------------------------
fit_linda <- linda(otu.tab  = d$ra_filtered,
                   meta     = meta_z,
                   formula  = "~ country + age_z + gender + (1 | subject_id)",
                   type     = "proportion",
                   prev.cut = 0,
                   lib.cut  = 0,
                   n.cores  = 1)

res_linda <- fit_linda$output[["countryRUS"]] |>
  rownames_to_column("taxon") |>
  as_tibble() |>
  transmute(taxon,
            est    = log2FoldChange,
            se     = lfcSE,
            df     = df,
            p      = pvalue,
            q      = p.adjust(pvalue, method = "BH"),
            lwr    = log2FoldChange - qt(0.95, df) * lfcSE,
            upr    = log2FoldChange + qt(0.95, df) * lfcSE,
            method = "LinDA-LMM")

saveRDS(res_linda, "res_linda_vatanen_071226.rds")
