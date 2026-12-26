library(tidyverse)
library(DiPPER)

d <- readRDS("data_vatanen_071226.rds")

fit_dipper <- dipper(
  assay = d$pa_filtered,
  meta = d$meta,
  formula = ~ country + infant_age + gender + (1 | subject_id),
  data.type = "pa",
  read.depth = "number_reads",
  min.present = 0,
  min.absent = 0,
  print.progress = 100,
  keep.pars = c("beta", "tau", "nu", "sigma_subj"),
  prior.sigma.subj = 3)

print(fit_dipper)

save(fit_dipper, file = 'fit_dipper_3_vatanen_091226.rds')