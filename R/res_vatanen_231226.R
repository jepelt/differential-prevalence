library(tidyverse)
library(DiPPER)

alpha     <- 0.10
date      <- "231226"
sigma_par <- "sigma_subj"   # name of the random effect SD in DiPPER's draws

f_dipper   <- "fit_dipper_vatanen_091226.rds"     # default prior, s = 1
f_dipper_3 <- "fit_dipper_3_vatanen_091226.rds"   # sensitivity, s = 3
f_other    <- "res_dpa_other_vatanen_231226.rds"  # glmer and MaAsLin3-DP
f_maaslin2 <- "res_maaslin2_vatanen_071226.rds"
f_linda    <- "res_linda_vatanen_071226.rds"

out_rds <- paste0("res_all_vatanen_", date, ".rds")
out_csv <- paste0("res_all_vatanen_", date, ".csv")


# DiPPER ------------------------------------------------------------------------
summarise_dipper <- function(file, prob = 1 - alpha) {
  nm  <- load(file)
  fit <- get(nm[1])
  
  s <- summary(fit, prob = prob) |>
    as_tibble() |>
    transmute(taxon, est = log_or, lwr, upr, q = pseudo_q)
  
  taxa_names <- fit$dipper_data$taxa_names
  draws      <- fit$draws
  cols       <- grep(paste0("^", sigma_par, "\\["), colnames(draws))
  
  if (length(cols) == 0)
    stop("no draws named '", sigma_par, "[...]'. Available parameters: ",
         paste(unique(sub("\\[.*$", "", colnames(draws))), collapse = ", "))
  if (length(cols) != length(taxa_names))
    stop("found ", length(cols), " random effect SDs for ",
         length(taxa_names), " taxa")
  
  s |> left_join(
    tibble(taxon   = taxa_names,
           sigma_d = apply(draws[, cols, drop = FALSE], 2, median)),
    by = "taxon")
}

d1 <- summarise_dipper(f_dipper)
d3 <- summarise_dipper(f_dipper_3)

stopifnot(setequal(d1$taxon, d3$taxon))


# The other methods -------------------------------------------------------------
other <- readRDS(f_other) |>
  rename(sigma_g = sigma, ok_g = ok) |>
  select(-any_of("msg"))

m2 <- readRDS(f_maaslin2) |>
  as_tibble() |>
  transmute(taxon, est_m2 = est, q_m2 = q)

li <- readRDS(f_linda) |>
  as_tibble() |>
  transmute(taxon, est_linda = est, q_linda = q)


# One row per species -----------------------------------------------------------
tab <- d1 |>
  transmute(taxon,
            est_d = est, lwr_d = lwr, upr_d = upr, q_d = q, sigma_d) |>
  left_join(d3 |> transmute(taxon, q_d3 = q, sigma_d3 = sigma_d), by = "taxon") |>
  left_join(other, by = "taxon") |>
  left_join(m2,    by = "taxon") |>
  left_join(li,    by = "taxon") |>
  arrange(q_d)


# Checks ------------------------------------------------------------------------
# These are the numbers quoted in the Results section.

sig <- function(q) sum((q < alpha) %in% TRUE)

cat("\n--- species:", nrow(tab), "---\n")
cat("findings  | DiPPER:", sig(tab$q_d),
    "| DiPPER s=3:", sig(tab$q_d3),
    "| LRT:", sig(tab$q_lrt),
    "| MaAsLin3-DP:", sig(tab$q_m3),
    "| Wald:", sig(tab$q_wald),
    "| MaAsLin2:", sig(tab$q_m2),
    "| LinDA:", sig(tab$q_linda), "\n")

cat("glmer     | fits failed:", sum(!tab$ok_g),
    "| sigma = 0:", sum(tab$singular, na.rm = TRUE),
    "| sigma > 5:", sum(tab$sigma_g > 5, na.rm = TRUE), "\n")

cat("DiPPER    | max sigma:", round(max(tab$sigma_d, na.rm = TRUE), 2),
    "| max sigma at s=3:", round(max(tab$sigma_d3, na.rm = TRUE), 2), "\n")

cat("agreement | significant under both s=1 and s=3:",
    sum((tab$q_d < alpha & tab$q_d3 < alpha) %in% TRUE),
    "| at s=3 only:",
    sum((tab$q_d >= alpha & tab$q_d3 < alpha) %in% TRUE), "\n")

miss <- tab |> summarise(across(everything(), ~ sum(is.na(.x)))) |>
  pivot_longer(everything(), names_to = "column", values_to = "n_missing") |>
  filter(n_missing > 0)
if (nrow(miss)) { cat("\ncolumns with missing values:\n"); print(miss) }


# Save --------------------------------------------------------------------------
saveRDS(tab, out_rds)
write_csv(tab, out_csv)