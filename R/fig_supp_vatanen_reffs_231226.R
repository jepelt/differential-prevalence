library(tidyverse)

tab <- readRDS("res_all_vatanen_231226.rds")

alpha <- 0.10

fs_taxon <- 5
fs_axis  <- 6
fs_title <- 9

n_blocks  <- 1      # side-by-side column blocks
row_mm    <- 1.7    # vertical space per species
hdr_gap   <- 1.0    # anchor of the header text above the first row
hdr_top   <- 2.5    # room above the anchor for the header text itself
sd_off    <- 0.1    # gap between the q-value and the SD in parentheses
right_pad <- 1.1    # room for the rightmost SD in parentheses


# Species found by DiPPER ------------------------------------------------------

# Ordered by DiPPER's pseudo q-value, strongest findings first.
d <- tab |>
  select(taxon, q_d, q_d3, q_lrt, sigma_d, sigma_d3, sigma_g) |>
  filter((q_d < alpha) %in% TRUE) |>
  arrange(q_d)

cat("\n--- Species found by DiPPER:", nrow(d), "of", nrow(tab),
    "| also found by LRT:", sum((d$q_lrt < alpha) %in% TRUE),
    "| also at s = 3:", sum((d$q_d3 < alpha) %in% TRUE),
    "| GLMM fits failed:", sum(is.na(d$sigma_g)),
    "| GLMM sigma > 5:", sum(d$sigma_g > 5, na.rm = TRUE),
    "| max DiPPER sigma:", round(max(d$sigma_d, na.rm = TRUE), 2), "---\n")

fmt_q <- function(q)
  ifelse(is.na(q), "\u2014",
         ifelse(q < 0.001, "<0.001", sprintf("%.3f", q)))

fmt_s <- function(s)
  ifelse(is.na(s), "",
         ifelse(s >= 100, sprintf("(%.0f)", s), sprintf("(%.2f)", s)))

rows_per <- ceiling(nrow(d) / n_blocks)

d <- d |>
  mutate(idx   = row_number(),
         block = ceiling(idx / rows_per),
         y     = -(idx - (block - 1) * rows_per))


# Cell positions ---------------------------------------------------------------
bx <- c(taxon = 0, d1 = 3.9, d3 = 5.7, lrt = 7.5)
bw <- 8.4                                                  # block pitch

cell <- bind_rows(
  d |> transmute(block, y, x = bx["taxon"], label = taxon,
                 hjust = 0, face = "italic", sig = NA),
  
  d |> transmute(block, y, x = bx["d1"], label = fmt_q(q_d),
                 hjust = 1, face = "plain", sig = (q_d   < alpha) %in% TRUE),
  d |> transmute(block, y, x = bx["d1"] + sd_off, label = fmt_s(sigma_d),
                 hjust = 0, face = "plain", sig = (q_d   < alpha) %in% TRUE),
  
  d |> transmute(block, y, x = bx["d3"], label = fmt_q(q_d3),
                 hjust = 1, face = "plain", sig = (q_d3  < alpha) %in% TRUE),
  d |> transmute(block, y, x = bx["d3"] + sd_off, label = fmt_s(sigma_d3),
                 hjust = 0, face = "plain", sig = (q_d3  < alpha) %in% TRUE),
  
  d |> transmute(block, y, x = bx["lrt"], label = fmt_q(q_lrt),
                 hjust = 1, face = "plain", sig = (q_lrt < alpha) %in% TRUE),
  d |> transmute(block, y, x = bx["lrt"] + sd_off, label = fmt_s(sigma_g),
                 hjust = 0, face = "plain", sig = (q_lrt < alpha) %in% TRUE)) |>
  mutate(x = x + (block - 1) * bw)

hdr <- expand_grid(block = seq_len(n_blocks),
                   tibble(x     = bx + c(0, rep(sd_off, 3)),
                          label = c("Species", "DiPPER\n(s = 1, default)",
                                    "DiPPER\n(s = 3)", "LRT"),
                          hjust = c(0, 0.5, 0.5, 0.5))) |>
  mutate(x = x + (block - 1) * bw, y = -1 + hdr_gap)


# Figure -----------------------------------------------------------------------
(fig <- ggplot() +
   geom_text(data = hdr, aes(x, y, label = label, hjust = hjust),
             fontface = "bold", size = fs_axis / .pt, vjust = 0,
             lineheight = 0.9) +
   geom_text(data = cell,
             aes(x, y, label = label, hjust = hjust,
                 fontface = face, colour = sig),
             size = fs_taxon / .pt, show.legend = FALSE) +
   scale_colour_manual(values = c("TRUE" = "#FA7413", "FALSE" = "grey25"),
                       na.value = "grey25") +
   scale_x_continuous(expand = expansion(add = c(0.3, right_pad))) +
   scale_y_continuous(expand = expansion(add = c(1.2, hdr_top))) +
   theme_void(base_size = fs_axis))

date <- format(Sys.Date(), "%d%m%y")
ggsave(plot = fig,
       filename = paste0('fig_supp_vatanen_reffs_', date, '.png'),
       width  = 130, dpi = 400,
       height = rows_per * row_mm + 20,
       units  = "mm", limitsize = FALSE,
       bg = 'white')