library(tidyverse)

tab <- readRDS("res_all_vatanen_231226.rds")

alpha   <- 0.10
est_cap <- 10         # |estimate| above this is a boundary artefact
se_cap  <- 100        # a standard error above this is degenerate

x_limits  <- c(0.005, 200)      # odds ratio scale
or_breaks <- c(0.01, 0.1, 1, 10, 100)

cols <- c("TRUE" = "#FA7413", "FALSE" = "grey45")

fs_taxon <- 5
fs_axis  <- 9
fs_title <- 10

arrow_len   <- 0.5    # length of the arrow stub, log units
arrow_head  <- 0.8    # arrowhead length, mm
arrow_angle <- 25     # half angle of the head, degrees

x_expand    <- 0.01   # padding around the axis, as a fraction of its range
arrow_inset <- 0.08   # how far inside the edge the arrow heads sit, log units

row_mm <- 1.5         # vertical space per species in the saved figure

lx <- log(x_limits)


# Species to show --------------------------------------------------------------

sel <- tab |>
  filter((q_d    < alpha) %in% TRUE |
           (q_m3   < alpha) %in% TRUE |
           (q_wald < alpha) %in% TRUE |
           (q_lrt  < alpha) %in% TRUE) |>
  pull(taxon)

cat("\n--- Species shown:", length(sel), "of", nrow(tab), "---\n")


# One row per species and method -----------------------------------------------
res <- bind_rows(
  tab |> transmute(taxon, est = est_d, lwr = lwr_d,   upr = upr_d,
                   se = NA_real_, q = q_d,    method = "DiPPER"),
  tab |> transmute(taxon, est = est_g, lwr = lwr_lrt, upr = upr_lrt,
                   se = NA_real_, q = q_lrt,  method = "LRT"),
  tab |> transmute(taxon, est = est_m3, lwr = lwr_m3, upr = upr_m3,
                   se = se_m3,    q = q_m3,   method = "MaAsLin3-DP"),
  tab |> transmute(taxon, est = est_g, lwr = lwr_g,   upr = upr_g,
                   se = se_g,     q = q_wald, method = "Wald")) |>
  filter(taxon %in% sel)

stopifnot(all(table(res$method) == length(sel)))


# What to draw -----------------------------------------------------------------
tax_order <- tab |>
  filter(taxon %in% sel) |>
  arrange(est_d) |>
  pull(taxon)

d <- res |>
  mutate(
    taxon  = factor(taxon, levels = tax_order),
    method = factor(method,
                    levels = c("DiPPER", "LRT", "MaAsLin3-DP", "Wald")),
    sig    = (q < alpha) %in% TRUE,
    
    computed   = !is.na(lwr) & !is.na(upr),
    degenerate = (abs(est) > est_cap & se > se_cap) %in% TRUE,
    
    lo = ifelse(is.finite(lwr), lwr, -Inf),
    hi = ifelse(is.finite(upr), upr,  Inf),
    
    show_point = is.finite(est) & abs(est) <= est_cap & !degenerate,
    show_int   = computed & !degenerate,
    na_mark    = (!computed & !show_point) | degenerate,
    
    pt_shape   = ifelse(show_int, 16, 1),
    
    est_p  = ifelse(show_point, est, NA_real_),
    lwr_p  = ifelse(show_int, pmax(lo, lx[1]), NA_real_),
    upr_p  = ifelse(show_int, pmin(hi, lx[2]), NA_real_),
    open_l = show_int & lo < lx[1],
    open_r = show_int & hi > lx[2])

cat("\n--- What is drawn ---\n")
d |>
  group_by(method) |>
  summarise(point      = sum(show_point),
            interval   = sum(show_int),
            one_sided  = sum(open_l | open_r),
            degenerate = sum(degenerate),
            na         = sum(na_mark),
            .groups = "drop") |>
  print()


# Figure -----------------------------------------------------------------------
d_na <- d |> filter(na_mark) |> mutate(x = exp(mean(lx)))

d_clip <- bind_rows(
  d |> filter(open_l) |>
    transmute(taxon, method, sig,
              x    = exp(lx[1] + arrow_len),
              xend = exp(lx[1] + arrow_inset)),
  d |> filter(open_r) |>
    transmute(taxon, method, sig,
              x    = exp(lx[2] - arrow_len),
              xend = exp(lx[2] - arrow_inset)))

p <- ggplot(d, aes(y = taxon)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_errorbarh(aes(xmin = exp(lwr_p), xmax = exp(upr_p), colour = sig),
                 height = 0, linewidth = 0.3, na.rm = TRUE) +
  geom_point(aes(x = exp(est_p), colour = sig, shape = pt_shape),
             size = 0.9, na.rm = TRUE) +
  facet_grid(. ~ method) +
  scale_x_log10(breaks = or_breaks, labels = as.character(or_breaks),
                expand = expansion(mult = x_expand)) +
  scale_y_discrete(expand = expansion(add = 0.6)) +
  scale_colour_manual(values = cols,
                      breaks = c("TRUE", "FALSE"),
                      labels = c("Significant", "Not significant"),
                      name   = NULL) +
  scale_shape_identity() +
  coord_cartesian(xlim = x_limits) +
  labs(x = "Differential prevalence (odds ratio)", y = NULL) +
  theme_classic(base_size = fs_axis) +
  theme(axis.text.y          = element_text(size = fs_taxon, face = "italic"),
        strip.text.x         = element_text(size = fs_axis),
        legend.position      = "bottom",
        legend.justification = "right",
        legend.direction     = "horizontal",
        legend.box.spacing   = unit(2, "pt"),
        legend.margin        = margin(0, 0, 2, 0),
        legend.key.size      = unit(3, "mm"),
        legend.text          = element_text(size = 8),
        axis.title.x         = element_text(margin = margin(t = 2)),
        panel.border         = element_rect(colour = "grey20", fill = NA,
                                            linewidth = 0.4))

# Arrow heads where an interval runs off the axis
if (nrow(d_clip) > 0) {
  p <- p + geom_segment(data = d_clip,
                        aes(x = x, xend = xend, y = taxon, yend = taxon,
                            colour = sig),
                        arrow = arrow(length = unit(arrow_head, "mm"),
                                      angle  = arrow_angle,
                                      type   = "closed"),
                        linewidth = 0.3, inherit.aes = FALSE,
                        show.legend = FALSE)
}

if (nrow(d_na) > 0) {
  p <- p + geom_text(data = d_na, aes(x = x, y = taxon), label = "N/A",
                     inherit.aes = FALSE, size = 1.8, colour = "grey50",
                     fontface = "bold")
}

p


date <- format(Sys.Date(), "%d%m%y")
ggsave(plot = p,
       filename = paste0('fig_7_vatanen_', date, '.png'),
       width  = 170, dpi = 300,
       height = 30 + row_mm * length(sel),
       units  = "mm", limitsize = FALSE,
       bg = 'white')


# Numbers for the caption ------------------------------------------------------

cat("\n--- Shown species per method ---\n")
d |>
  group_by(method) |>
  summarise(significant = sum(sig),
            no_estimate = sum(na_mark),
            .groups = "drop") |>
  print()

# The interval should exclude one exactly for the species a method calls
# significant. Anything off the diagonal is worth checking before submission.
cat("\n--- Significance against the interval ---\n")
d |>
  filter(show_int) |>
  mutate(excludes = (lo > 0 | hi < 0) %in% TRUE) |>
  count(method, sig, excludes) |>
  print(n = Inf)