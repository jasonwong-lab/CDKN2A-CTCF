#!/usr/bin/env Rscript
# Figure 4B.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(patchwork)
})

project <- Sys.getenv("CDKN2B_PROJECT", unset = "")
if (!nzchar(project)) {
  stop("Set CDKN2B_PROJECT to the analysis directory.", call. = FALSE)
}
ins_dir <- file.path(project, "highRes/insulation_25kb")
script_dir <- dirname(normalizePath(sub("^--file=", "", commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))][1])))

sample_map <- c(
  "2690_norm" = "M-III-9",
  "2696_norm" = "M-III-12",
  "BJ_replicate1" = "BJ 1",
  "BJ_replicate2" = "BJ 2"
)
sample_cols <- c(
  "M-III-9" = "#542788",
  "M-III-12" = "#2B83BA",
  "BJ 1" = "#1A9B8A",
  "BJ 2" = "#E34A33"
)
window_files <- c(
  "1Mb" = "1mb", "1.5Mb" = "1.5mb", "2Mb" = "2mb", "2.5Mb" = "2.5mb",
  "3Mb" = "3mb", "3.5Mb" = "3.5mb", "4Mb" = "4mb"
)
regions <- data.frame(
  region = c(
    "chr9: 22.00 - 22.05 Mb", "chr9: 22.05 - 22.10 Mb",
    "chr9: 22.10 - 22.15 Mb", "chr9: 22.15 - 22.20 Mb"
  ),
  win_start = c(22000000, 22050000, 22100000, 22150000),
  win_end = c(22050000, 22100000, 22150000, 22200000),
  stringsAsFactors = FALSE
)

read_bed <- function(sample_id, window_label, window_tag) {
  path <- file.path(ins_dir, paste0(sample_id, ".insulation_", window_tag, ".bed"))
  df <- read.delim(
    path, header = FALSE, comment.char = "#", strip.white = TRUE,
    col.names = c("chr", "start", "end", "name", "score", "strand")
  )
  df$chr <- sub("^chr", "", as.character(df$chr), ignore.case = TRUE)
  df$start <- as.numeric(df$start)
  df$end <- as.numeric(df$end)
  df$score <- as.numeric(df$score)
  df$sample_id <- sample_id
  df$window <- window_label
  df$mid <- (df$start + df$end) / 2
  df
}

tracks <- bind_rows(lapply(names(sample_map), function(sample_id) {
  bind_rows(lapply(names(window_files), function(window_label) {
    read_bed(sample_id, window_label, window_files[[window_label]])
  }))
}))
tracks <- tracks %>% filter(chr == "9", is.finite(score))

ref_mean <- tracks %>%
  filter(!(mid >= 20e6 & mid <= 24e6)) %>%
  group_by(sample_id, window) %>%
  summarise(ref_mean = mean(score), .groups = "drop")

locus <- bind_rows(lapply(seq_len(nrow(regions)), function(i) {
  r <- regions[i, ]
  tracks %>%
    filter(mid > r$win_start, mid <= r$win_end) %>%
    group_by(sample_id, window) %>%
    summarise(insulation_score = mean(score), n_bins = n(), .groups = "drop") %>%
    mutate(region = r$region)
})) %>%
  inner_join(ref_mean, by = c("sample_id", "window")) %>%
  mutate(
    score_adj = insulation_score - ref_mean,
    sample = factor(sample_map[sample_id], levels = unname(sample_map)),
    group = ifelse(sample_id %in% c("2690_norm", "2696_norm"), "M-A", "BJ")
  )
locus$region <- factor(locus$region, levels = regions$region)
locus$window <- factor(locus$window, levels = names(window_files))
stopifnot(all(locus %>% count(region, sample) %>% pull(n) == 7))

p_label <- function(p) {
  e <- floor(log10(p))
  m <- p / 10^e
  sprintf("atop('Wilcoxon rank-sum', italic(p) == %.1f %%*%% 10^{%d})", m, e)
}

panels <- lapply(seq_along(levels(locus$region)), function(i) {
  reg <- levels(locus$region)[i]
  dat <- locus %>% filter(region == reg)
  y <- dat$score_adj
  span <- max(diff(range(y)), 0.08)
  pv <- wilcox.test(y[dat$group == "M-A"], y[dat$group == "BJ"], exact = FALSE)$p.value
  y1 <- max(y) + 0.10 * span
  y2 <- y1 + 0.07 * span
  y_lab <- y2 + 0.16 * span
  ggplot(dat, aes(x = sample, y = score_adj, colour = sample)) +
    geom_jitter(position = position_jitter(width = 0.14, height = 0, seed = 1),
                size = 2.4, alpha = 0.95, stroke = 0) +
    stat_summary(fun = mean, geom = "crossbar", width = 0.55, fatten = 0, linewidth = 0.55) +
    scale_colour_manual(values = sample_cols) +
    scale_x_discrete(drop = FALSE) +
    annotate("segment", x = 1, xend = 2, y = y1, yend = y1, linewidth = 0.4) +
    annotate("segment", x = 3, xend = 4, y = y1, yend = y1, linewidth = 0.4) +
    annotate("segment", x = 1.5, xend = 1.5, y = y1, yend = y2, linewidth = 0.4) +
    annotate("segment", x = 3.5, xend = 3.5, y = y1, yend = y2, linewidth = 0.4) +
    annotate("segment", x = 1.5, xend = 3.5, y = y2, yend = y2, linewidth = 0.4) +
    annotate("text", x = 2.5, y = y_lab, label = p_label(pv), parse = TRUE, size = 3.3) +
    scale_y_continuous(limits = c(min(y) - 0.06 * span, max(y) + 0.52 * span), expand = c(0, 0)) +
    labs(
      y = if (i == 1) "Normalized insulation\n(local/chr9 excl. 20-24 Mb)" else NULL,
      title = reg
    ) +
    theme_classic(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, colour = "black", size = 11),
      axis.text.y = element_text(colour = "black", size = 11),
      axis.title.x = element_blank(),
      axis.title.y = element_text(size = 12, colour = "black", lineheight = 0.95),
      legend.position = "none",
      panel.grid = element_blank(),
      plot.title = element_text(size = 12, hjust = 0.5),
      plot.margin = margin(6, 10, 4, 6)
    )
})

p <- wrap_plots(panels, ncol = 4, nrow = 1)
out <- file.path(script_dir, "figure_4B.pdf")
grDevices::cairo_pdf(out, width = 14.8, height = 3.9)
print(p)
invisible(dev.off())
message("Wrote ", out)
