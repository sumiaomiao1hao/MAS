## =========================================================
##  JASA-style barplots: UNI vs NSP (shared legend right)
##  - clean classic look + light major grid
##  - no black axis lines
##  - shared legend on the right, longer legend keys
##  - consistent method order: sMAS first, then mMAS
## =========================================================
library(ggplot2)
library(reshape2)
library(latex2exp)
library(patchwork)
library(viridis)

## -------------------------
## Helper: JASA-ish theme for bar plots
## -------------------------
theme_jasa_bar <- function(base_size = 11, base_family = "serif"){
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      plot.title = element_text(face="bold", hjust=0.5, size=base_size+2),
      axis.title = element_text(size=base_size+1),
      axis.text  = element_text(size=base_size),
      
      axis.line  = element_blank(),
      axis.ticks = element_blank(),
      
      panel.grid.major = element_line(color="grey85", linewidth=0.3),
      panel.grid.minor = element_blank(),
      
      legend.title = element_blank(),
      legend.text  = element_text(size=base_size),
      legend.key.width  = unit(2.0, "lines"),
      legend.key.height = unit(1.0, "lines"),
      
      plot.margin = margin(6, 6, 6, 6)
    )
}

method_levels <- c("sMAS-SUF","sMAS-OPT","mMAS-SUF","mMAS-OPT")

## -------------------------
## Build data function
## -------------------------
make_dat <- function(S, C1, C2, C3, C4, D){
  dat <- data.frame(S, round(log(D^2 / cbind(C1, C2, C3, C4)^2, 10), 3))
  names(dat) <- c("Size","sMAS-SUF","sMAS-OPT","mMAS-SUF","mMAS-OPT")
  dat$Size <- factor(dat$Size, levels = c("1000","5000","10000"))
  dat <- melt(dat, variable.name="Method", value.name="MSE")
  dat$Method <- factor(dat$Method, levels = method_levels)
  dat
}

S <- c("1000","5000","10000")

## -------------------------
## UNI data
## -------------------------
C1 <- c(0.494,0.211,0.1482)
C2 <- c(0.143,0.031,0.023)
C3 <- c(0.489,0.209,0.147)
C4 <- c(0.14,0.031,0.023)
D  <- c(0.663,0.285,0.2)

dat_uni <- make_dat(S, C1, C2, C3, C4, D)

## -------------------------
## NSP data
## -------------------------
C1 <- c(0.469,0.199,0.141)
C2 <- c(0.136,0.03,0.023)
C3 <- c(0.464,0.199,0.14)
C4 <- c(0.135,0.031,0.023)
D  <- c(0.628,0.267,0.19)

dat_nsp <- make_dat(S, C1, C2, C3, C4, D)

## -------------------------
## Plot function
## -------------------------
make_bar <- function(dat, ttl, show_legend = FALSE){
  ggplot(dat, aes(x=Size, y=MSE, fill=Method)) +
    geom_col(width=0.60, position=position_dodge(width=0.70)) +
    geom_hline(yintercept=0, linewidth=0.4, linetype=3, color="gray60") +
    geom_text(
      aes(label = sprintf("%.1f", MSE)),
      position = position_dodge(width=0.70),
      vjust = -0.25, size = 3
    ) +
    scale_fill_viridis_d(begin=0, end=0.85, option="D", breaks=method_levels) +
    scale_y_continuous(breaks=seq(0, 2, 0.5), limits=c(0, 2), expand=expansion(mult=c(0, 0.08))) +
    labs(x=TeX("$n$"), y=TeX("$\\log_{10}(MSE\\ ratio)$"), title=ttl) +
    theme_jasa_bar() +
    theme(legend.position = if (show_legend) "right" else "none")
}

p1 <- make_bar(dat_uni, "UNI", show_legend = FALSE)
p2 <- make_bar(dat_nsp, "NSP", show_legend = TRUE)

## -------------------------
## Combine with shared legend
## -------------------------
p <- (p1 | p2) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "right",
    legend.key.width  = unit(1.0, "lines"),
    legend.key.height = unit(1.0, "lines")
  ) &
  guides(
    shape = guide_legend(override.aes = list(size = 1))
  )

p

## (Optional) save
ggsave("logit_rela_mse.pdf", p, width=7.25, height=3.6, units="in")
