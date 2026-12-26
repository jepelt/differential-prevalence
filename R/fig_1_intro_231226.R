library(tidyverse)
library(patchwork)
library(logistf)


# Parameters -------------------------------------------------------------------

# Data and inference
n_per_group <- 5
n_taxa      <- 5
alpha       <- 0.20  

# Output
out_width   <- 170           # mm
out_height  <- 70            # mm
panel_ratio <- c(1.4, 1)     # relative widths of panels a and b

# Fonts, in pt
fs_axis_text  <- 9
fs_axis_title <- 10
fs_header     <- 12          # the Control and Case labels
fs_lgnd_text  <- 9
fs_lgnd_title <- 10
key_size      <- 0.78        # legend key, cm

# Colours
col_present <- "#2C7BB6"
col_absent  <- "grey80"
col_edge    <- "grey50"      # boundary-case estimates in panel b

# Axis titles
x_title  <- "Subjects (samples)"
y_title  <- "Taxonomic features"
or_title <- "Differential prevalence (OR)"

# Spacing below the matrix
x_title_top    <- -12        # matrix to the x title, smaller is closer
x_title_bottom <- 0          # x title to the legend
y_title_gap    <- 6          # y title to the feature names
legend_gap     <- -17        # further offset of the whole legend
left_margin    <- 4

# Geometry of the matrix
x_gap    <- 6
x_range  <- c(0.5, 11.5)
y_range  <- c(0.4, n_taxa + 1.1)   # shared by both panels, keeps rows aligned
header_y <- n_taxa + 1.00

# Boundary-case ellipses
ell_a    <- n_per_group / 2 + 0.35 # horizontal semi-axis, one group wide
ell_b    <- 0.62                   # vertical semi-axis

# Boundary-case annotation
bc_show   <- TRUE            # FALSE drops the ellipses, lines and text
bc_label  <- "Boundary\ncases"
bc_x      <- -0.3            # right edge of the text, left is more negative
bc_y      <- -0.75           # height of the text, down is more negative
bc_seg_x  <- -0.25            # where the connecting lines start
bc_seg_y  <- -0.25           # height they fan out from
bc_angle  <- 195             # degrees, where a line meets its ellipse.
bc_color  <- "#E41A1C"
bc_size   <- 9               # text size, pt
bc_face   <- "bold"
bc_alpha  <- 0.6             # of the text, the lines and ellipses are fainter


# Function to run logistic regression for presence/absence data ----------------
run_dpa <- function(df) {
  
  df <- mutate(df, group = factor(group, levels = c("Control", "Case")))
  
  check_separation <- df |>
    group_by(group) |>
    summarise(is_constant = n_distinct(pa) == 1, .groups = "drop")
  is_edge <- any(check_separation$is_constant)
  
  fit <- logistf(pa ~ group, data = df, alpha = alpha)
  
  list(
    est = coef(fit)["groupCase"],
    lower = fit$ci.lower["groupCase"],
    upper = fit$ci.upper["groupCase"],
    significant = fit$prob["groupCase"] < alpha,
    edge_case = is_edge
  )
}


# Data -------------------------------------------------------------------------
d <- tibble(
  id = rep(1:(n_per_group * 2), n_taxa),
  group = rep(c(rep("Control", n_per_group), rep("Case", n_per_group)),
              n_taxa),
  taxon = rep(paste("Feature", LETTERS[1:n_taxa]), each = n_per_group * 2),
  
  pa = c(1, 1, 1, 1, 0,   0, 1, 0, 0, 0, # Feature A
         1, 0, 0, 1, 1,   1, 1, 1, 1, 0, # Feature B
         0, 0, 0, 0, 0,   0, 1, 1, 0, 1, # Feature C
         0, 1, 1, 0, 0,   0, 0, 0, 1, 0, # Feature D
         1, 1, 1, 1, 1,   1, 1, 1, 0, 1) # Feature E
)

res <- d |>
  group_by(taxon) |>
  reframe(as_tibble(run_dpa(pick(everything()))))

# Shared vertical positions for the two panels. Feature A is on top.
feature_y <- setNames(n_taxa:1, paste("Feature", LETTERS[1:n_taxa]))

res <- mutate(res, y = feature_y[taxon])


# A: P/A matrix ----------------------------------------------------------------

dA <- d |>
  mutate(
    x  = ifelse(group == "Control", id, id + 1),
    y  = feature_y[taxon],
    pa = factor(pa, levels = c(0, 1))
  )

# Group labels, in place of the facet strips
headers <- tibble(
  x     = c(mean(1:n_per_group), mean(1:n_per_group) + n_per_group + 1),
  y     = header_y,
  label = c("Control", "Case")
)

bnd <- d |>
  group_by(taxon, group) |>
  summarise(constant = n_distinct(pa) == 1, .groups = "drop") |>
  filter(constant) |>
  mutate(
    x_c = ifelse(group == "Control",
                 mean(1:n_per_group),
                 mean(1:n_per_group) + n_per_group + 1),
    y   = feature_y[taxon],
    key = paste(taxon, group)
  )

hl_ellipses <- bnd |>
  rowwise() |>
  reframe(
    key = key,
    x = x_c + ell_a * cos(seq(0, 2 * pi, length.out = 200)),
    y = y   + ell_b * sin(seq(0, 2 * pi, length.out = 200))
  )

# Text in the corner, with one line fanning out to each ellipse
annot_txt <- tibble(x = bc_x, y = bc_y, label = bc_label)


annot_seg <- tibble(
  x    = bc_seg_x,
  y    = bc_seg_y,
  xend = bnd$x_c + ell_a * cos(bc_angle * pi / 180),
  yend = bnd$y   + ell_b * sin(bc_angle * pi / 180)
)

bc_layers <- if (bc_show) list(
  geom_segment(data = annot_seg,
               aes(x = x, xend = xend, y = y, yend = yend),
               inherit.aes = FALSE,
               color = bc_color, linewidth = 0.6, alpha = bc_alpha * .55),
  geom_text(data = annot_txt, aes(x = x, y = y, label = label),
            inherit.aes = FALSE, hjust = 1, lineheight = 0.9,
            color = bc_color, size = bc_size / .pt, fontface = bc_face,
            alpha = bc_alpha),
  geom_path(data = hl_ellipses, aes(x = x, y = y, group = key),
            inherit.aes = FALSE,
            color = bc_color, linewidth = 1.1, alpha = bc_alpha * .7)
)

(pA <- ggplot(dA, aes(x = x, y = y)) +
    geom_tile(aes(fill = pa), color = "white", linewidth = 1.5) +
    bc_layers +
    geom_text(data = headers, aes(x = x, y = y, label = label),
              inherit.aes = FALSE,
              size = fs_header / .pt, color = "grey30") +
    coord_cartesian(xlim = x_range, ylim = y_range,
                    clip = "off") +
    scale_fill_manual(values = c("0" = col_absent, "1" = col_present),
                      name = "Observation",
                      labels = c("Absent", "Present")) +
    scale_y_continuous(breaks = feature_y, labels = names(feature_y)) +
    labs(y = y_title, x = x_title) +
    theme_classic() +
    theme(
      axis.title.x = element_text(size = fs_axis_title, color = "grey30",
                                  margin = margin(t = x_title_top,
                                                  b = x_title_bottom)),
      axis.title.y = element_text(size = fs_axis_title, color = "grey30",
                                  margin = margin(r = y_title_gap)),
      axis.text.x = element_blank(),
      axis.text.y = element_text(size = fs_axis_text, color = "grey30"),
      legend.title = element_text(size = fs_lgnd_title),
      legend.text = element_text(size = fs_lgnd_text,
                                 margin = margin(l = 0)),
      legend.position = "bottom",
      legend.key.size = unit(key_size, "cm"),
      legend.key.spacing.x = unit(12, "pt"),
      legend.box.spacing = unit(0, "pt"),
      legend.margin = margin(t = 0, b = 0, unit = "pt"),
      legend.box.margin = margin(t = legend_gap),
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      plot.margin = margin(t = 2, r = 2, b = 2, l = left_margin, unit = "pt")
    )
)


# B: DPA results ---------------------------------------------------------------

(pB <- ggplot(res, aes(x = exp(est), y = y)) +
   geom_vline(xintercept = 1, linetype = "dashed", color = "grey60") +
   geom_errorbarh(aes(xmin = exp(lower), xmax = exp(upper), color = edge_case),
                  height = 0.0, linewidth = 0.6) +
   geom_point(aes(color = edge_case), size = 1.5) +
   geom_text(data = filter(res, edge_case), aes(label = "?"),
             vjust = -0.4, color = col_edge, size = 5, fontface = "bold") +
   scale_x_log10(breaks = c(0.1, 1, 10), labels = c("0.1", "1", "10")) +
   scale_color_manual(values = c("TRUE" = col_edge, "FALSE" = "black")) +
   coord_cartesian(ylim = y_range) +
   labs(x = or_title, y = NULL) +
   theme_classic() +
   theme(
     axis.text.y = element_blank(),
     axis.ticks.y = element_blank(),
     axis.line.y = element_blank(),
     axis.text.x = element_text(size = fs_axis_text, color = "grey30"),
     axis.title.x = element_text(size = fs_axis_title,
                                 margin = margin(t = 12, unit = "pt")),
     legend.position = "none"
   ))


# Combine panels A and B -------------------------------------------------------

(p_combined <- pA + free(pB, type = 'label') +
   plot_layout(widths = panel_ratio) +
   plot_annotation(tag_levels = 'a') &
   theme(plot.tag = element_text(face = "bold"))
)

date <- format(Sys.Date(), "%d%m%y")
ggsave(plot = p_combined, file = paste0("fig_1_intro_", date, ".png"),
       width = out_width, height = out_height, unit = 'mm', dpi = 300,
       bg = 'white')