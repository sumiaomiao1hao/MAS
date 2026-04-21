library(ggplot2)
library(reshape2)
library(latex2exp)
library(patchwork)
library(viridis)

# Plain, sMAS-SUF, sMAS-APP, mMAS-SUF, mMAS-APP
# the first 6 rows: NB ("UNI" "UNI" "UNI" "NSP" "NSP" "NSP")
# the last 6 rows: NSE ("UNI" "UNI" "UNI" "NSP" "NSP" "NSP")

DATA = matrix(c(0.021, 0.031, 0.017, 0.032, 0.017,
                0.007, 0.007, 0.003, 0.007, 0.003,
                0.005, 0.004, 0.002, 0.005, 0.002,
                0.016, 0.031, 0.026, 0.032, 0.004,
                0.005, 0.007, 0.005, 0.007, 0.001,
                0.004, 0.004, 0.003, 0.005, 0.001,
                0.440, 0.336, 0.129, 0.333, 0.089,
                0.192, 0.145, 0.051, 0.144, 0.028,
                0.136, 0.103, 0.037, 0.102, 0.021,
                0.418, 0.317, 0.123, 0.318, 0.081,
                0.185, 0.140, 0.050, 0.140, 0.028,
                0.130, 0.099, 0.036, 0.099, 0.021), 12, 5, byrow = TRUE)

S <- rep(c(1000, 5000, 10000), 2)

dat <- data.frame(S, DATA)
names(dat) <- c("Size","Plain","sMAS-SUF","sMAS-APP","mMAS-SUF","mMAS-APP")
dat$h2  <- rep(rep(c("UNI","NSP"), rep(3,2)), 2)
dat$cri <- factor(rep(c("NB","NSE"), rep(6,2)), levels = c("NB","NSE"))

dat <- melt(dat, variable.name = "Method", value.name = "Res", id = c("Size","h2","cri"))

theme_grid <- function(base_size = 11, base_family = "serif"){
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      plot.title   = element_text(face = "bold", hjust = 0.5, size = base_size + 2),
      axis.title   = element_text(size = base_size + 1),
      axis.text    = element_text(size = base_size),
      
      axis.line    = element_blank(),
      axis.ticks   = element_blank(),
      
      panel.grid.major = element_line(color = "grey85", size = 0.3),
      panel.grid.minor = element_blank(),
      
      legend.title = element_blank(),
      legend.text  = element_text(size = base_size),
      legend.key.width  = unit(2.2, "lines"),
      legend.key.height = unit(1.0, "lines"),
      
      plot.margin  = margin(6, 6, 6, 6)
    )
}

method_levels <- c(
  "Plain",
  "sMAS-SUF","sMAS-APP",
  "mMAS-SUF","mMAS-APP"
)
dat$Method <- factor(dat$Method, levels = method_levels)

shps <- c("Plain"=0, "sMAS-SUF"=16, "sMAS-APP"=17, "mMAS-SUF"=1, "mMAS-APP"=2)


make_panel_NB <- function(h2_name, cri_name, show_legend = FALSE){
  d <- dat[dat$h2 == h2_name & dat$cri == cri_name, ]
  
  ggplot(d, aes(x = Size, y = Res, color = Method, shape = Method, group = Method)) +
    geom_line(size = 0.6, linetype = 2) +
    geom_point(size = 2.1, stroke = 0.7) +
    geom_hline(yintercept = 0, size = 0.4, linetype = 3, color = "gray60") +
    coord_cartesian(ylim = c(0, 0.05)) +
    scale_x_continuous(breaks = c(1000, 5000, 10000)) +
    scale_shape_manual(values = shps, breaks = method_levels) +
    scale_color_viridis_d(begin = 0.95, end = 0.05, option = "H", breaks = method_levels) +
    labs(x = TeX("$n$"), y = NULL, title = cri_name) +
    theme_grid() +
    theme(legend.position = if (show_legend) "right" else "none")
}

make_panel_NSE <- function(h2_name, cri_name, show_legend = FALSE){
  d <- dat[dat$h2 == h2_name & dat$cri == cri_name, ]
  
  ggplot(d, aes(x = Size, y = Res, color = Method, shape = Method, group = Method)) +
    geom_line(size = 0.6, linetype = 2) +
    geom_point(size = 2.1, stroke = 0.7) +
    geom_hline(yintercept = 0, size = 0.4, linetype = 3, color = "gray60") +
    coord_cartesian(ylim = c(0, 0.5)) +
    scale_x_continuous(breaks = c(1000, 5000, 10000)) +
    scale_shape_manual(values = shps, breaks = method_levels) +
    scale_color_viridis_d(begin = 0.95, end = 0.05, option = "H", breaks = method_levels) +
    labs(x = TeX("$n$"), y = NULL, title = cri_name) +
    theme_grid() +
    theme(legend.position = if (show_legend) "right" else "none")
}

# 只保留第一行（UNI）
a1 <- make_panel_NB("UNI", "NB")
a2 <- make_panel_NSE("UNI", "NSE", show_legend = TRUE)

p <- (a1 | a2) +
  plot_layout(guides = "collect") &
  theme(
    legend.position   = "right",
    legend.key.width  = unit(2.2, "lines"),
    legend.key.height = unit(1.0, "lines")
  )

p

ggsave("glmm_nb_nse.pdf", p, width = 7.25, height = 2.4, units = "in")