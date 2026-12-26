library(tidyverse)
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

sl <- 0.10


# Metrics ----------------------------------------------------------------------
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


# Shared settings --------------------------------------------------------------
colors <- c('DiPPER'      = '#CD534CFF',
            'Wald'        = '#EFC000FF',
            'LRT'         = '#8F7700FF',
            'Firth'       = '#6A3D9AFF',
            'MaAsLin3-DP' = '#0073C2FF',
            'LDM-DP'      = '#003C67FF')

method_levels <- c('MaAsLin3-DP', 'Wald', 'LDM-DP', 'Firth', 'LRT', 'DiPPER')

# Methods that return finite intervals. LRT has none, and LDM's coefficient is
# on its own scale with no interval attached.
interval_methods <- c('DiPPER', 'Firth', 'MaAsLin3-DP')

template_labs <- c(
  'original_16s_ob_goodrich_OB'   = 'Small/sparse effects\n(Obesity)',
  'original_sg_YachidaS_2019_CRC' = 'Medium effects\n(CRC)',
  'original_sg_JieZ_2017'         = 'Large effects\n(ACVD)')

res_metrics <- map_dfr(res_all, ~ calc_metrics(.x$res, alpha = sl) |>
                         mutate(data_id = .x$data_id,
                                n = .x$n,
                                rep = .x$rep,
                                .before = 1)) |>
  mutate(method = recode(method, 'LDM' = 'LDM-DP'),
         method = factor(method, levels = method_levels),
         data_id = factor(data_id, levels = names(template_labs)))

res_summary <- res_metrics |>
  group_by(data_id, n, method) |>
  summarise(n_rep = n(),
            se_fdr = sd(fdr) / sqrt(n()),
            se_power = sd(power, na.rm = TRUE) / sqrt(n()),
            se_coverage = sd(coverage, na.rm = TRUE) / sqrt(n()),
            median_n_tp = median(n_tp),
            median_n_sig = median(n_sig),
            fdr_pooled = sum(n_fp) / sum(n_sig),
            across(c(n_sig, n_tp, n_fp, fdr, power, coverage, ci_width,
                     est_mae, n_taxa, n_na),
                   ~ mean(.x, na.rm = TRUE)),
            .groups = 'drop') |>
  relocate(se_fdr, .after = fdr) |>
  relocate(se_power, .after = power)


# Shared plot pieces -----------------------------------------------------------
pd <- position_dodge(width = 0.08)

col_guide <- guide_legend(reverse = TRUE,
                          override.aes = list(linewidth = 0.8,
                                              size = 2.0,
                                              alpha = 1))

emphasis <- function(d) {
  d |> mutate(is_dipper = method == 'DiPPER',
              lwd = if_else(is_dipper, 1.0, 0.6),
              psize = if_else(is_dipper, 2.4, 1.6),
              alph = if_else(is_dipper, 1.0, 0.55))
}

d_line     <- res_summary |> emphasis()
d_int_line <- d_line |> filter(method %in% interval_methods)

line_theme <- theme_classic(base_size = 10) +
  theme(strip.background = element_blank(),
        strip.text = element_text(size = 11, lineheight = 1.1),
        axis.text = element_text(size = 9),
        axis.title =  element_text(size = 11),
        panel.border = element_rect(colour = 'grey80', fill = NA,
                                    linewidth = 0.3),
        panel.spacing.x = unit(3, 'mm'),
        legend.title = element_blank(),
        legend.text = element_text(size = 9),
        legend.key.width = unit(6, 'mm'))

box_theme <- theme_classic(base_size = 10) +
  theme(strip.background = element_blank(),
        strip.text = element_text(size = 11, lineheight = 1.1),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        axis.text.y = element_text(size = 8),
        axis.title.y =  element_text(size = 11),
        axis.title.x = element_blank(),
        panel.border = element_rect(colour = 'grey80', fill = NA,
                                    linewidth = 0.3),
        panel.spacing = unit(2, 'mm'),
        legend.position = 'none')

n_labs <- function(x) paste('N =', x)

date <- format(Sys.Date(), '%d%m%y')


# Figure: distribution of the per-dataset FDP ----------------------------------

# The means in S1 hide how variable the FDP is from dataset to dataset, which
# is what these boxes show. A box sitting at zero means the method rejected
# nothing in most datasets of that cell, since FDP is zero by convention then.
(p_s2 <- ggplot(res_metrics, aes(method, fdr, color = method)) +
   geom_hline(yintercept = sl, linetype = 'dashed', color = 'gray40') +
   geom_jitter(width = 0.22, height = 0, size = 0.5, alpha = 0.18) +
   geom_boxplot(alpha = 0, outlier.shape = NA, width = 0.6,
                linewidth = 0.4) +
   facet_grid(data_id ~ n,
              labeller = labeller(data_id = template_labs, n = n_labs)) +
   scale_color_manual(values = colors) +
   labs(y = 'False discovery proportion') +
   box_theme)

ggsave(plot = p_s2, filename = paste0('fig_supp_sim_fdp_', date, '.png'),
       width = 170, height = 185, dpi = 300, unit = 'mm', bg = 'white')


# Figure: distribution of the number of true positives -------------------------
log10p <- function(x) log10(x + 1)

(p_s3 <- ggplot(res_metrics, aes(method, log10p(n_tp), color = method)) +
    geom_jitter(width = 0.22, height = 0, size = 0.5, alpha = 0.18) +
    geom_boxplot(alpha = 0, outlier.shape = NA, width = 0.6,
                 linewidth = 0.4) +
    facet_grid(data_id ~ n,
               labeller = labeller(data_id = template_labs, n = n_labs)) +
    scale_y_continuous(breaks = log10p(c(0, 1, 3, 10, 30, 100, 300)),
                       labels = c('0', '1', '3', '10', '30', '100', '300')) +
    scale_color_manual(values = colors) +
    labs(y = 'Number of true positives') +
    box_theme)

ggsave(plot = p_s3, filename = paste0('fig_supp_sim_tp_', date, '.png'),
       width = 170, height = 185, dpi = 300, unit = 'mm', bg = 'white')


# Figure: intervals by scenario and sample size --------------------------------
d_int_line <- d_line |> filter(method %in% interval_methods)

(p_s4_cov <- ggplot(d_int_line, aes(n, coverage, color = method)) +
    geom_hline(yintercept = 1 - sl, linetype = 'dashed', color = 'gray40') +
    geom_line(aes(linewidth = lwd, alpha = alph), position = pd) +
    geom_errorbar(aes(ymin = coverage - 2 * se_coverage,
                      ymax = coverage + 2 * se_coverage, alpha = alph),
                  width = 0.05, linewidth = 0.4, position = pd,
                  show.legend = FALSE) +
    geom_point(aes(size = psize, alpha = alph), position = pd) +
    facet_wrap(~ data_id, labeller = labeller(data_id = template_labs)) +
    scale_x_log10(breaks = c(40, 100, 300)) +
    scale_y_continuous(limits = c(0.84, 0.96),
                       breaks = seq(0.85, 0.95, 0.05)) +
    scale_color_manual(values = colors, guide = col_guide) +
    scale_linewidth_identity() + scale_size_identity() +
    scale_alpha_identity() +
    labs(x = NULL, y = 'Interval coverage') +
    line_theme)

(p_s4_wid <- ggplot(d_int_line, aes(n, ci_width, color = method)) +
    geom_line(aes(linewidth = lwd, alpha = alph), position = pd) +
    geom_point(aes(size = psize, alpha = alph), position = pd) +
    facet_wrap(~ data_id, labeller = labeller(data_id = template_labs)) +
    scale_x_log10(breaks = c(40, 100, 300)) +
    scale_y_continuous(limits = c(0, NA)) +
    scale_color_manual(values = colors, guide = col_guide) +
    scale_linewidth_identity() + scale_size_identity() +
    scale_alpha_identity() +
    labs(x = 'Sample size (N)', y = 'Mean interval width\n(log odds)') +
    line_theme)

(p_s4 <- p_s4_cov / p_s4_wid +
    plot_layout(guides = 'collect') +
    plot_annotation(tag_levels = 'a') &
    theme(legend.position = 'right',
          plot.tag = element_text(face = 'bold'),
          plot.margin = margin(t = 1, r = 2, b = 1, l = 1, unit = 'mm')))

ggsave(plot = p_s4, filename = paste0('fig_supp_sim_intervals_', date, '.png'),
       width = 170, height = 140, dpi = 300, unit = 'mm', bg = 'white')


# Excel tables -----------------------------------------------------------------
d_int <- map_dfr(res_all, ~ .x$res |>
                   select(method, sim_id, lwr, upr, true_beta)) |>
  mutate(method = recode(method, 'LDM' = 'LDM-DP')) |>
  filter(method %in% interval_methods, !is.na(lwr), !is.na(upr))

tab_intervals <- d_int |>
  group_by(method) |>
  summarise(n_obs = n(),
            coverage = mean(lwr < true_beta & upr > true_beta),
            ci_width = mean(upr - lwr),
            .groups = 'drop')

tab_overall <- res_metrics |>
  group_by(method) |>
  summarise(n_sim = n(),
            se_fdr = sd(fdr) / sqrt(n()),
            se_power = sd(power, na.rm = TRUE) / sqrt(n()),
            median_n_tp = median(n_tp),
            median_n_sig = median(n_sig),
            n_zero_rejections = sum(n_sig == 0),
            fdr_pooled = sum(n_fp) / sum(n_sig),
            across(c(n_sig, n_tp, n_fp, fdr, power, coverage, ci_width,
                     est_mae, n_taxa, n_na),
                   ~ mean(.x, na.rm = TRUE)),
            .groups = 'drop') |>
  relocate(se_fdr, .after = fdr) |>
  relocate(se_power, .after = power)


as_text <- function(d) {
  d |> mutate(across(where(is.factor), as.character))
}

writexl::write_xlsx(
  list(overall        = as_text(tab_overall),
       by_scenario_n  = as_text(res_summary),
       intervals      = as_text(tab_intervals),
       per_dataset    = as_text(res_metrics)),
  paste0('res_sim_supplementary_', date, '.xlsx'))