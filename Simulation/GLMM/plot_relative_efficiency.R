

library(ggplot2)
library(reshape2)
library(latex2exp)
library(patchwork)
library(viridis)

## -------------------------
## JASA-ish theme
## -------------------------
theme_bar <- function(base_size = 10, base_family = "serif"){
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      plot.title = element_text(face="bold", hjust=0.5, size=base_size+1),
      axis.title = element_text(size=base_size),
      axis.text  = element_text(size=base_size-1),

      axis.line  = element_blank(),
      axis.ticks = element_blank(),

      panel.grid.major = element_line(color="grey85", linewidth=0.3),
      panel.grid.minor = element_blank(),

      legend.title = element_blank(),
      legend.text  = element_text(size=base_size-1),
      legend.key.width  = unit(2.0, "lines"),
      legend.key.height = unit(1.0, "lines"),

      plot.margin = margin(6, 6, 6, 6)
    )
}

method_levels <- c(
  "sMAS-SUF","sMAS-APP",
  "mMAS-SUF","mMAS-APP"
)

make_dat <- function(S, C1, C3, C4, C6, D, title){
  dat <- data.frame(S, round(log(D^2 / cbind(C1, C3, C4, C6)^2, 10), 3))
  names(dat) <- c("Size", "sMAS-SUF", "sMAS-APP", "mMAS-SUF", "mMAS-APP")
  dat$Size <- factor(dat$Size, levels = c("1000","5000","10000"))
  dat <- melt(dat, variable.name="Method", value.name="MSE")
  dat$Method <- factor(dat$Method, levels = method_levels)
  dat$panel <- title
  dat
}

make_bar <- function(dat, ttl, show_legend = FALSE){
  ggplot(dat, aes(x=Size, y=MSE, fill=Method)) +
    geom_col(
      width=0.60,
      position=position_dodge(width=0.72)
    ) +
    geom_hline(yintercept=0, linewidth=0.4, linetype=3, color="gray60") +
    geom_text(
      aes(label = sprintf("%.1f", MSE)),
      position = position_dodge(width=0.72),
      vjust = -0.25,
      size = 2.6
    ) +
    scale_fill_viridis_d(begin=0, end=0.85, option="D", breaks=method_levels) +
    scale_y_continuous(
      breaks = seq(0, 2, 0.5),
      limits = c(0, 2),
      expand = expansion(mult = c(0, 0.08))
    ) +
    labs(
      x = TeX("$n$"),
      y = TeX("$\\log_{10}(MSE\\ ratio)$"),
      title = ttl
    ) +
    theme_bar() +
    theme(legend.position = if (show_legend) "right" else "none")
}


S  <- c("1000","5000","10000")
C1 <- c(0.338, 0.146, 0.103)
C2 <- c(0.134, 0.049, 0.035)
C3 <- c(0.130, 0.051, 0.037)
C4 <- c(0.335, 0.144, 0.102)
C5 <- c(0.100, 0.025, 0.018)
C6 <- c(0.090, 0.029, 0.021)
D  <- c(0.441, 0.192, 0.137)

dat_uni <- make_dat(S, C1, C3, C4, C6, D, "UNI")

## =========================================================
## NSP
## =========================================================
C1 <- c(0.319, 0.140, 0.099)
C2 <- c(0.128, 0.048, 0.034)
C3 <- c(0.126, 0.050, 0.036)
C4 <- c(0.319, 0.140, 0.099)
C5 <- c(0.089, 0.023, 0.017)
C6 <- c(0.081, 0.028, 0.021)
D  <- c(0.419, 0.185, 0.131)

dat_nsp <- make_dat(S, C1, C3, C4, C6, D, "NSP")

## -------------------------
## Make plots + combine with shared legend
## -------------------------
p1 <- make_bar(dat_uni, "UNI", show_legend = FALSE)
p2 <- make_bar(dat_nsp, "NSP", show_legend = TRUE)

p <- (p1 | p2) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "right",
    legend.key.width  = unit(1.0, "lines"),
    legend.key.height = unit(1.0, "lines")
  ) &
  guides(
    fill = guide_legend(override.aes = list(alpha = 1))
  )

p

## (Optional) save
ggsave("glmm_rela_mse.pdf", p, width=7.25, height=3.6, units="in")
