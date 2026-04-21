library(ggplot2)
library(reshape2)
library(latex2exp)
library(patchwork)
library(viridis)

# =========================================================
# Data
# =========================================================

DATA <- matrix(c(
  0.061, 0.207, 0.076,  0.04,
  0.829, 1.903, 0.337, 0.341,
  0.015, 0.147, 0.01, 0.006,
  0.251, 1.163, 0.074, 0.052,
  0.012, 0.145, 0.006, 0.004,
  0.175, 1.123, 0.051,  0.037
), 4, 6)

S <- rep(c(100, 1000, 2000), 2)

dat <- data.frame(
  S,
  rbind(t(DATA[, seq(1, 6, 2)]), t(DATA[, seq(2, 6, 2)]))
)

names(dat) <- c("Size", "Plain","NW-APP", "sMAS-APP", "mMAS-APP")
dat$h2  <- rep(rep("UNI", 3), 2)
dat$cri <- factor(rep(c("NB", "NSE"), rep(3, 2)), levels = c("NB", "NSE"))

dat <- melt(
  dat,
  variable.name = "Method",
  value.name    = "Res",
  id = c("Size", "h2", "cri")
)

# =========================================================
# Factor levels and plotting symbols
# =========================================================

method_levels <- c("Plain", "NW-APP", "sMAS-APP", "mMAS-APP")
dat$Method <- factor(dat$Method, levels = method_levels)

shps <- c("Plain"=0, "NW-APP"=16, "sMAS-APP"=17, "mMAS-APP"=1)

ylim_list <- list(
  NB  = c(0, 2),
  NSE = c(0, 2)
)


theme_grid <- function(base_size = 11, base_family = "serif") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      plot.title   = element_text(face = "bold", hjust = 0.5, size = base_size + 2),
      axis.title   = element_text(size = base_size + 1),
      axis.text    = element_text(size = base_size),

      axis.line    = element_blank(),
      axis.ticks   = element_blank(),

      panel.grid.major = element_line(color = "grey85", linewidth = 0.3),
      panel.grid.minor = element_blank(),

      legend.title = element_blank(),
      legend.text  = element_text(size = base_size),
      legend.key.width  = unit(2.2, "lines"),
      legend.key.height = unit(1.0, "lines"),

      plot.margin = margin(6, 6, 6, 6)
    )
}

# =========================================================
# Panel function
# =========================================================

make_panel <- function(cri_name) {
  d <- subset(dat, h2 == "UNI" & cri == cri_name)

  ggplot(d, aes(x = Size, y = Res, color = Method, shape = Method, group = Method)) +
    geom_line(linewidth = 0.6, linetype = 2) +
    geom_point(size = 2.1, stroke = 0.7) +
    geom_hline(yintercept = 0, linewidth = 0.4, linetype = 3, color = "gray60") +
    coord_cartesian(ylim = ylim_list[[cri_name]]) +
    scale_x_continuous(breaks = c(100, 1000, 2000)) +
    scale_shape_manual(values = shps, breaks = method_levels) +
    scale_color_viridis_d(
      begin  = 0.95,
      end    = 0.05,
      option = "H",
      breaks = method_levels
    ) +
    labs(
      x = TeX("$n$"),
      y = NULL,
      title = cri_name
    ) +
    theme_grid() +
    theme(legend.position = "none")
}

# =========================================================
# Panels
# =========================================================

a1 <- make_panel("NB")
a2 <- make_panel("NSE")

# left blank column to match previous layout style
row1 <- ggplot() +
  annotate("text", x = 1, y = 1, label = "", angle = 90, size = 6, family = "serif") +
  theme_void()

# =========================================================
# Layout
# =========================================================

layoutplot <- "
abbbbcccc
"

plotlist <- list(
  a = row1,
  b = a1,
  c = a2
)

p <- wrap_plots(plotlist, guides = "collect", nrow = 1, design = layoutplot) &
  theme(
    legend.position   = "right",
    legend.key.width  = unit(2.2, "lines"),
    legend.key.height = unit(1.0, "lines")
  )

p

ggsave("glmm_nw.pdf", p, width = 7.25, height = 4.2, units = "in")
