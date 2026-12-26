library(tidyverse)

tab <- readRDS("res_all_vatanen_231226.rds")

alpha <- 0.10

fs_taxon <- 5
fs_axis  <- 6.5

methods <- tribble(
  ~label,          ~est_col,    ~q_col,
  "DiPPER",        "est_d",     "q_d",
  "LRT",           "est_g",     "q_lrt",
  "Wald",          "est_g",     "q_wald",
  "MaAsLin3-DP",   "est_m3",    "q_m3",
  "MaAsLin2 (DA)", "est_m2",    "q_m2",
  "LinDA (DA)",    "est_linda", "q_linda"
)

n_dpa <- 4   # the white rule goes after this many columns

dir_pos    <- "Higher in Russian Karelia"  # a positive estimate means this
dir_neg    <- "Higher in Finland"          # a negative estimate means this
sig_by     <- "any"        # "any", or one of methods$label
ord_method <- "DiPPER"     # species are ordered by this method
row_mm     <- 1.6          # vertical space per species

miss <- setdiff(c(methods$est_col, methods$q_col), names(tab))
if (length(miss)) stop("Columns not in tab: ", paste(miss, collapse = ", "))


# One row per species and method -----------------------------------------------

long <- bind_rows(pmap(methods, function(label, est_col, q_col)
  tibble(taxon  = tab$taxon,
         method = label,
         est    = tab[[est_col]],
         q      = tab[[q_col]]))) |>
  mutate(method = factor(method, levels = methods$label),
         status = case_when(
           is.na(q) | is.na(est)    ~ "Did not converge",
           !((q < alpha) %in% TRUE) ~ "Not significant",
           est > 0                  ~ dir_pos,
           TRUE                     ~ dir_neg))


# Species to show --------------------------------------------------------------
# Significant by at least one of the methods above, or by sig_by alone.

sig_long <- long |> filter(status %in% c(dir_pos, dir_neg))
if (sig_by != "any") sig_long <- sig_long |> filter(method == sig_by)
sig_tax <- unique(sig_long$taxon)

# Species are ordered by sign(est) * (1 - q) under ord_method, so that the
# strongest findings sit at the two ends.

ord <- long |>
  filter(taxon %in% sig_tax, method == ord_method) |>
  mutate(score = sign(est) * (1 - q)) |>
  arrange(desc(score)) |>
  pull(taxon)

d <- long |>
  filter(taxon %in% sig_tax) |>
  mutate(taxon = factor(taxon, levels = rev(ord)))

cat("\n--- Species shown:", length(sig_tax), "of", nrow(tab), "---\n")
d |>
  count(method, status) |>
  pivot_wider(names_from = status, values_from = n, values_fill = 0) |>
  print(width = Inf)


# Figure -----------------------------------------------------------------------

fills <- setNames(c("#FA7413", "#2B6CB0", "grey88", "white"),
                  c(dir_pos, dir_neg, "Not significant", "Did not converge"))

(fig <- ggplot(d, aes(method, taxon, fill = status)) +
    geom_tile(colour = "grey70", linewidth = 0.25) +
    geom_vline(xintercept = n_dpa + 0.5, linewidth = 1.5, colour = "white") +
    scale_fill_manual(values = fills, breaks = names(fills)) +
    scale_x_discrete(position = "top", expand = expansion(0)) +
    scale_y_discrete(expand = expansion(0)) +
    labs(x = NULL, y = NULL, fill = NULL) +
    guides(fill = guide_legend(ncol = 1)) +
    theme_minimal(base_size = fs_axis) +
    theme(axis.text.y      = element_text(face = "italic", size = fs_taxon,
                                          hjust = 1),
          axis.text.x.top  = element_text(size = fs_axis, angle = 0,
                                          hjust = 0.5, margin = margin(b = 2)),
          axis.ticks       = element_blank(),
          panel.grid       = element_blank(),
          legend.position  = "right",
          legend.key.size  = unit(3, "mm"),
          legend.text      = element_text(size = fs_axis),
          plot.margin      = margin(4, 2, 2, 2)))

date <- format(Sys.Date(), "%d%m%y")
ggsave(plot = fig,
       filename = paste0('fig_supp_vatanen_sgn_', date, '.png'),
       width  = 170, dpi = 200,
       height = length(sig_tax) * row_mm + 30,
       units  = "mm", limitsize = FALSE,
       bg = 'white')