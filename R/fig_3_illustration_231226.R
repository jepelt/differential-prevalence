library(tidyverse)
library(patchwork)

load('res_dipper_default_110526.rds')
load('res_wald_030226.rds')
load('meta_090625.rds')
load('data_meta_taxa_090625.rds')


# Parameters -------------------------------------------------------------------
sl      <- 0.10              # significance level, also the target FCR
est_cap <- 10                # |estimate| above this is treated as non-finite

n_show    <- 25              # taxa per panel, the first ones alphabetically
na_x      <- -0.3            # x position of the "N/A" labels
or_breaks <- c(0.01, 0.1, 1, 10, 100)
x_limits  <- c(-5.5, 5.5)

out_width  <- 170            # mm
out_height <- 180

col_sig    <- '#FA7413'
col_nonsig <- 'grey40'

drop_provisional <- TRUE     # drop taxa with provisional MetaPhlAn names

lab_sig    <- 'Significant\n(Excludes OR = 1)'
lab_nonsig <- 'Non-significant\n(Includes OR = 1)'

lab_dipper <- 'DiPPER'
lab_unadj  <- 'Standard (Wald)\nUnadjusted'
lab_fcr    <- 'Standard (Wald)\nMultiplicity adjusted'

method_order <- c(lab_dipper, lab_unadj, lab_fcr)

null_data     <- 'null_sg_ZellerG_2014_CRC_3'
original_data <- 'original_sg_GuptaA_2019'


# Frequentist results ----------------------------------------------------------
res_freq <- res_wald |>
  bind_rows() |>
  filter(data_id %in% c(null_data, original_data)) |>
  mutate(method = lab_unadj,
         lwr = est - qnorm(1 - sl / 2) * se,
         upr = est + qnorm(1 - sl / 2) * se) |>
  select(method, data_id, taxon, est, p, se, lwr, upr)

t <- res_freq |> 
  left_join(meta_taxa, by = c('data_id', 'taxon'))

t |> group_by(data_id) |> summarize(n = n())


# FCR-adjusted intervals (Benjamini & Yekutieli 2005).
res_fcr <- res_freq |>
  group_by(data_id) |>
  mutate(
    n_tests   = sum(!is.na(p)),
    p_bh      = p.adjust(p, method = 'BH'),
    selected  = !is.na(p_bh) & p_bh <= sl,
    n_sel     = sum(selected),
    sl_fcr    = pmax(n_sel, 1) * sl / n_tests,
    qnorm_fcr = qnorm(1 - sl_fcr / 2)
  ) |>
  ungroup() |>
  mutate(method = lab_fcr,
         lwr = est - qnorm_fcr * se,
         upr = est + qnorm_fcr * se) |>
  select(method, data_id, taxon, est, lwr, upr, n_tests, n_sel, sl_fcr)


# DiPPER results ---------------------------------------------------------------
res_dipper <- res_dipper_default |>
  map(~ .$res_beta) |>
  bind_rows() |>
  filter(data_id %in% c(null_data, original_data)) |>
  mutate(method = lab_dipper) |>
  select(method, data_id, taxon, est, lwr = lwr90, upr = upr90)


# Checks -----------------------------------------------------------------------
stopifnot(
  length(setdiff(res_dipper$taxon, res_freq$taxon)) == 0,
  length(setdiff(res_freq$taxon, res_dipper$taxon)) == 0
)

# The FCR levels actually used
res_fcr |>
  distinct(data_id, n_tests, n_sel, sl_fcr) |>
  mutate(interval_level = 1 - sl_fcr) |>
  print()


# Data preparation -------------------------------------------------------------
prepare_panel <- function(id) {
  
  d <- bind_rows(res_freq, res_fcr, res_dipper) |>
    left_join(meta_taxa, by = c('data_id', 'taxon')) |>
    left_join(metas, by = 'data_id') |>
    filter(data_id == id) |>
    filter(taxon != 'g__', !str_detect(taxon, 'g___')) |>
    filter(prevl != 1) |>
    mutate(taxon = str_replace(taxon, 'g__', ''))
  
  if (drop_provisional) d <- filter(d, !str_detect(taxon, '\\['))
  
  keep <- sort(unique(d$taxon))[1:n_show]
  
  d <- d |>
    filter(taxon %in% keep) |>
    mutate(
      method = factor(method, levels = method_order),
      Result = ifelse(lwr > 0 | upr < 0, lab_sig, lab_nonsig),
      Result = factor(Result, levels = c(lab_nonsig, lab_sig))
    )
  
  stopifnot(!any(is.na(d$method)))
  stopifnot(all(abs(d$est[d$method == lab_dipper]) <= est_cap))
  
  d
}


# Plotting ---------------------------------------------------------------------
plot_panel <- function(d, title) {
  
  d_na <- d |>
    filter(abs(est) > est_cap, method != lab_dipper) |>
    mutate(est = na_x)
  
  d_fin <- d |> filter(abs(est) <= est_cap)
  
  ggplot(d_fin, aes(x = est, y = taxon, color = Result)) +
    geom_vline(xintercept = 0, linetype = '22', color = 'grey0') +
    geom_errorbarh(aes(xmin = lwr, xmax = upr), height = 0) +
    geom_point(size = 1) +
    geom_text(data = d_na, aes(x = est, y = taxon), inherit.aes = FALSE,
              label = 'N/A', color = col_nonsig, size = 2.0,
              vjust = 0.5, hjust = 1.0, fontface = 'bold') +
    facet_grid(. ~ method) +
    scale_x_continuous(breaks = log(or_breaks), labels = or_breaks) +
    scale_y_discrete(limits = rev) +
    scale_color_manual(values = setNames(c(col_nonsig, col_sig),
                                         c(lab_nonsig, lab_sig))) +
    coord_cartesian(xlim = x_limits) +
    labs(x = 'Differential prevalence (OR)', y = NULL, title = title) +
    theme_classic(base_size = 10) +
    theme(
      axis.title.y = element_blank(),
      axis.text.y  = element_text(size = 6),
      strip.text.x = element_text(size = 9),
      legend.position = 'top',
      legend.title = element_blank(),
      legend.text  = element_text(size = 9),
      panel.border = element_rect(colour = 'grey0', fill = NA,
                                  linewidth = 0.5),
      axis.line    = element_line(color = 'grey0'),
      axis.ticks   = element_line(color = 'grey0'),
      plot.margin  = margin(t = 0, r = 5, b = 10, l = 5),
      plot.title   = element_text(size = 11, face = 'bold', hjust = 0,
                                  margin = margin(t = -8, b = 5))
    )
}

(p1 <- plot_panel(prepare_panel(null_data),
                  'Null dataset (no true differences)'))

(p2 <- plot_panel(prepare_panel(original_data),
                  'Colorectal cancer vs. healthy (India)'))


# Combine and save -------------------------------------------------------------
(p <- (p1 / p2) +
   plot_layout(nrow = 2, guides = 'collect') +
   plot_annotation(tag_levels = 'a') &
   theme(legend.position = 'bottom',
         legend.title = element_blank(),
         legend.text = element_text(size = 9),
         plot.tag = element_text(size = 14, face = 'bold'))
)

date <- format(Sys.Date(), '%d%m%y')
ggsave(filename = paste0('fig_3_illustration_', date, '.png'),
       plot = p, width = out_width, height = out_height, dpi = 300,
       unit = 'mm', bg = 'white')