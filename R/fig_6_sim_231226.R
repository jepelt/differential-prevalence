library(tidyverse)
library(ggrepel)
library(ggbeeswarm)
library(patchwork)

res_files <- c('res_dipper_091126.rds',
               'res_firth_091126.rds',
               'res_maaslin3_091126.rds',
               'res_wald_091126.rds',
               'res_lrt_091126.rds',
               'res_ldm_091126.rds')

res_all <- res_files |>
  map(readRDS) |>
  list_flatten()

# Significance level
sl <- 0.10


# Calculate benchmarking metrics -----------------------------------------------
calc_metrics <- function(d, alpha) {
  
  stopifnot(length(unique(d$method)) == 1)
  
  sig <- !is.na(d$q) & d$q < alpha
  null <- d$true_beta == 0
  wrong_sign <- sign(d$est) != sign(d$true_beta)
  fp <- sig & (null | wrong_sign)
  tp <- sig & !null & !wrong_sign
  
  # Note: According to a standard convention FDR = 0 when nothing is rejected.
  res <- tibble(
    method = d$method[1],
    sim_id = d$sim_id[1],
    n_sig = sum(sig),
    n_tp = sum(tp),
    n_fp = sum(fp),
    fdr = if(sum(sig)){sum(fp) / sum(sig)}else{0},
    power = if(any(!null)){mean(tp[!null])}else{NA_real_},
    coverage = mean(d$lwr < d$true_beta & d$upr > d$true_beta, na.rm = TRUE),
    ci_width = mean(d$upr - d$lwr, na.rm = TRUE),
    est_mae = mean(abs(d$est - d$true_beta), na.rm = TRUE),
    n_taxa = nrow(d),
    n_na = sum(is.na(d$est))
  )
  
  return(res)
}

# Calculate metrics for each dataset and method
res_metrics <- map_dfr(res_all, ~ calc_metrics(.x$res, alpha = sl) |>
                         mutate(data_id = .x$data_id,
                                n = .x$n,
                                rep = .x$rep,
                                .before = 1)
)


# Summarize over all simulated datasets ----------------------------------------
colors <- c('DiPPER'      = '#CD534CFF',
            'Wald'        = '#EFC000FF',
            'LRT'         = '#8F7700FF',
            'Firth'       = '#6A3D9AFF',
            'MaAsLin3-DP' = '#0073C2FF',
            'LDM-DP'      = '#003C67FF')

method_levels <- c('DiPPER', 'LRT', 'Firth', 'LDM-DP', 'Wald', 'MaAsLin3-DP')


res_overall <- res_metrics |>
  group_by(method) |>
  summarise(n_sim = n(),
            se_fdr = sd(fdr) / sqrt(n()),
            se_power = sd(power, na.rm = TRUE) / sqrt(n()),
            median_n_tp = median(n_tp),
            median_n_sig = median(n_sig),
            fdr_pooled = sum(n_fp) / sum(n_sig),
            across(c(n_sig, n_tp, n_fp, fdr, power, coverage, ci_width,
                     est_mae, n_taxa, n_na),
                   ~ mean(.x, na.rm = TRUE)),
            .groups = 'drop') |>
  mutate(method = recode(method, 'LDM' = 'LDM-DP'),
         method = factor(method, levels = method_levels)) |>
  arrange(method) |>
  relocate(se_fdr, .after = fdr) |>
  relocate(se_power, .after = power)

print(res_overall, width = Inf)


# Create figure ----------------------------------------------------------------
d_scatter <- res_overall |>
  mutate(alpha_point = if_else(method == 'DiPPER', 1.0, 0.7),
         point_size = if_else(method == 'DiPPER', 4.6, 4.0),
         nudge_x_vals = case_when(method == 'Firth'       ~ -0.018,
                                  method == 'LDM-DP'      ~  0.018,
                                  method == 'MaAsLin3-DP' ~ -0.008,
                                  method == 'Wald'        ~  0.020,
                                  method == 'DiPPER'      ~ -0.004,
                                  method == 'LRT'         ~  0.004,
                                  TRUE ~ 0),
         nudge_y_vals = case_when(method == 'Firth'       ~  1.1,
                                  method == 'LDM-DP'      ~ -1.1,
                                  method == 'MaAsLin3-DP' ~  1.2,
                                  method == 'Wald'        ~  0.4,
                                  method == 'DiPPER'      ~  0.6,
                                  method == 'LRT'         ~ -0.6,
                                  TRUE ~ 0)) |>
  # DiPPER last, so it is drawn on top of the others.
  arrange(method == 'DiPPER')


# Panel a: FDR against true positives
(p_scatter <- ggplot(d_scatter, aes(x = fdr, y = median_n_tp, color = method)) +
    geom_vline(xintercept = 0, linetype = 'solid', color = 'gray40',
               linewidth = .2) +
    geom_hline(yintercept = 0, linetype = 'solid', color = 'gray40',
               linewidth = .2) +
    geom_vline(xintercept = sl, linetype = 'dashed', color = 'gray40') +
    geom_errorbarh(aes(xmin = pmax(fdr - 2 * se_fdr, 0),
                       xmax = fdr + 2 * se_fdr),
                   height = 0,
                   linewidth = .7,
                   alpha = 0.7) +
    geom_point(aes(size = point_size + 0), color = 'white', alpha = 1) +
    geom_point(aes(size = point_size, alpha = alpha_point)) +
    geom_text_repel(aes(label = method),
                    color = 'black',
                    nudge_x = d_scatter$nudge_x_vals,
                    nudge_y = d_scatter$nudge_y_vals,
                    fontface = 'plain',
                    size = 3.5,
                    box.padding = 0.6,
                    point.padding = 0.30,
                    force = 15,
                    min.segment.length = 0,
                    segment.size = 0.3,
                    segment.color = 'grey50',
                    max.overlaps = Inf,
                    show.legend = FALSE) +
    scale_color_manual(values = colors) +
    scale_x_continuous(breaks = seq(0, 0.25, 0.05), limits = c(0, 0.13)) +
    scale_y_continuous(breaks = seq(0, 30, 2), limits = c(0, 8.2)) +
    scale_size_identity() +
    scale_alpha_identity() +
    labs(x = 'False discovery rate',
         y = 'Median number of true positives') +
    theme_classic(base_size = 11) +
    theme(legend.position = 'none',
          axis.title = element_text(size = 11,
                                    margin = margin(t = 0, r = 1, b = 0, l = 0)),
          axis.text = element_text(size = 10))
)


# Panel b: Distribution of true positives
md_q75 <- function(x) {
  median(x) + .001 * quantile(x, 0.75)
}

log10p <- function(x) log10(x + 1)

d_distr <- res_metrics |>
  mutate(method = recode(method, 'LDM' = 'LDM-DP'),
         method = fct_reorder(method, n_tp, .fun = md_q75))

(p_distr <- ggplot(d_distr, aes(method, log10p(n_tp), color = method)) +
    geom_hline(yintercept = 0, linetype = 'solid', color = 'gray40',
               linewidth = .2) +
    ggbeeswarm::geom_quasirandom(size = 0.7, alpha = .2, width = 0.3,
                                 bandwidth = 0.5) +
    geom_boxplot(alpha = .0, outlier.shape = NA, width = 0.6) +
    scale_y_continuous(breaks = log10p(c(0, 1, 3, 10, 30, 100, 300)),
                       labels = c('0', '1', '3', '10', '30', '100', '300')) +
    scale_color_manual(values = colors) +
    labs(y = 'Number of true positives') +
    theme_classic(base_size = 11) +
    theme(axis.title.x = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
          axis.title.y = element_text(size = 11,
                                      margin = margin(t = 0, r = 1, b = 0,
                                                      l = 0)),
          axis.text.y = element_text(size = 10),
          legend.position = 'none')
)


# Panel c: Interval width against coverage
interval_methods <- c('DiPPER', 'Firth', 'MaAsLin3-DP')

d_int <- map_dfr(res_all, ~ .x$res |>
                   select(method, sim_id, lwr, upr, true_beta)) |>
  mutate(method = recode(method, 'LDM' = 'LDM-DP')) |>
  filter(method %in% interval_methods, !is.na(lwr), !is.na(upr))

res_interval <- d_int |>
  group_by(method) |>
  summarise(n_obs = n(),
            coverage = mean(lwr < true_beta & upr > true_beta),
            ci_width = mean(upr - lwr),
            .groups = 'drop') |>
  left_join(
    d_int |>
      group_by(method, sim_id) |>
      summarise(cov = mean(lwr < true_beta & upr > true_beta),
                wid = mean(upr - lwr),
                .groups = 'drop') |>
      group_by(method) |>
      summarise(se_coverage = sd(cov) / sqrt(n()),
                se_width = sd(wid) / sqrt(n()),
                .groups = 'drop'),
    by = 'method') |>
  mutate(method = factor(method, levels = method_levels),
         alpha_point = if_else(method == 'DiPPER', 1.0, 0.7),
         point_size = if_else(method == 'DiPPER', 4.6, 4.0)) |>
  arrange(method == 'DiPPER')

print(res_interval, width = Inf)

(p_interval <- ggplot(res_interval, aes(coverage, ci_width, color = method)) +
    geom_vline(xintercept = 1 - sl, linetype = 'dashed', color = 'gray40') +
    geom_hline(yintercept = 0, linetype = 'solid', color = 'gray40',
               linewidth = .2) +
    # geom_errorbarh(aes(xmin = coverage - 2 * se_coverage,
    #                    xmax = coverage + 2 * se_coverage),
    #                height = 0, linewidth = .7, alpha = 0.7) +
    geom_point(aes(size = point_size + 0), color = 'white', alpha = 1) +
    geom_point(aes(size = point_size, alpha = alpha_point)) +
    geom_text_repel(aes(label = method),
                    color = 'black',
                    fontface = 'plain',
                    size = 3.5,
                    box.padding = 0.7,
                    point.padding = 0.30,
                    force = 15,
                    min.segment.length = 0,
                    segment.size = 0.3,
                    segment.color = 'grey50',
                    max.overlaps = Inf,
                    show.legend = FALSE) +
    scale_color_manual(values = colors) +
    scale_x_continuous(limits = c(0.85, 0.95), breaks = c(0.85, 0.90, 0.95)) +
    scale_y_continuous(limits = c(0, 2.2)) +
    scale_size_identity() +
    scale_alpha_identity() +
    labs(x = 'Interval coverage',
         y = 'Mean interval width') +
    theme_classic(base_size = 11) +
    theme(legend.position = 'none',
          axis.title = element_text(size = 11,
                                    margin = margin(t = 0, r = 1, b = 0,
                                                    l = 0)),
          axis.text = element_text(size = 10))
)

# Combine and save -------------------------------------------------------------
(p_final <- free(p_scatter, type = 'label') +
   free(p_distr, type = 'label') +
   free(p_interval, type = 'label') +
   plot_layout(widths = c(1.0, 1.0, 1.0)) +
   plot_annotation(tag_levels = 'a') &
   theme(plot.tag = element_text(face = 'bold'),
         plot.margin = margin(t = 1, r = 1, b = -4, l = 1, unit = 'mm')))

date <- format(Sys.Date(), '%d%m%y')

ggsave(plot = p_final,
       filename = paste0('fig_6_sim_', date, '.png'),
       width = 170, height = 120, dpi = 300, unit = 'mm',
       bg = 'white')

writexl::write_xlsx(res_overall |> mutate(method = as.character(method)),
                    paste0('res_fig_6_sim_overall_', date, '.xlsx'))