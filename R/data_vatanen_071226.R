library(curatedMetagenomicData)
library(tidyverse)

# Load data for Finnish and Russian (Karelian) infants -------------------------
meta_0 <- sampleMetadata |>
  filter(study_name == "VatanenT_2016") |>
  filter(age == 0, country %in% c("FIN", "RUS")) |>
  mutate(country = factor(country, levels = c("FIN", "RUS")),
         gender = factor(gender),
         subject_id = factor(subject_id)) |> 
  select(study_name, sample_id, subject_id,
         country, infant_age, gender, number_reads)

# Metadata summary
summary(meta_0)
meta_0 |> 
  group_by(subject_id) |>
  summarize(n_samples = n()) |>
  dplyr::count(n_samples)

meta_0 |> distinct(subject_id, .keep_all = T) |> dplyr::count(country)


# Fetch abundance data
tse <- returnSamples(meta_0,
                     "relative_abundance",
                     rownames = "short",
                     counts = TRUE)

meta <- colData(tse) |> as.data.frame()


# Filter and prepare abundance data for different methods ----------------------
counts <- assay(tse, "relative_abundance")

# Make sure that the sample IDs match
stopifnot(identical(rownames(meta), colnames(counts)))

pa <- 1 * (counts > 0)
ra <- t(t(counts) / colSums(counts))

n_present <- rowSums(counts > 0)
n_absent  <- ncol(counts) - n_present

keep_dpa <- n_present >= 5 & n_absent >= 5
keep_daa <- n_present >= 5

pa_filtered <- pa[keep_dpa, , drop = FALSE]
ra_filtered <- ra[keep_daa, , drop = FALSE]


# Save data --------------------------------------------------------------------
d_vatanen <- list(meta = meta,
                  pa_filtered = pa_filtered,
                  ra_filtered = ra_filtered)

saveRDS(d_vatanen, file = "data_vatanen_071226.rds")
