library(tidyverse)

in_dir <- 'dipper_sim'
data_file <- 'data_sim_091126.rds'
out_file <- 'res_dipper_091126.rds'


# Combine the array task files -------------------------------------------------
files <- list.files(in_dir, pattern = '\\.rds$', full.names = TRUE)
message(length(files), ' files')

fits <- files |>
  map(readRDS) |>
  list_flatten()

stopifnot(!anyDuplicated(names(fits)))


# Check that nothing is missing ------------------------------------------------
sim <- readRDS(data_file)
missing <- setdiff(names(sim$sim_data), names(fits))

message(length(fits), '/', length(sim$sim_data), ' datasets')
if (length(missing)){
  message('MISSING:\n', paste(missing, collapse = '\n'))}

map_dfr(fits, ~ tibble(data_id = .x$data_id, n = .x$n)) |>
  count(data_id, n) |>
  pivot_wider(names_from = n, values_from = nn, names_prefix = 'n_') |>
  print()


# MCMC diagnostics -------------------------------------------------------------
diag <- map_dfr(fits, ~ .x$fits |> mutate(data_id = .x$data_id, n = .x$n))

diag |>
  group_by(data_id, n) |>
  summarise(ok = mean(ok),
            mins = mean(secs) / 60,
            max_rhat = max(max_rhat),
            min_ess_bulk = min(min_ess_bulk),
            min_ess_tail = min(min_ess_tail),
            any_divergent = sum(num_divergent > 0),
            .groups = 'drop') |>
  print()


saveRDS(fits, out_file)
message('saved ', out_file)