
library(ggplot2)
library(reshape2)
library(latex2exp)
library(scales)
library(viridis)


squash_axis <- function(from, to, factor) {
  trans <- function(x) {
    isq <- x > from & x < to
    ito <- x >= to
    x[isq] <- from + (x[isq] - from)/factor
    x[ito] <- from + (to - from)/factor + (x[ito] - to)
    x
  }
  inv <- function(x) {
    isq <- x > from & x < from + (to - from)/factor
    ito <- x >= from + (to - from)/factor
    x[isq] <- from + (x[isq] - from) * factor
    x[ito] <- to + (x[ito] - (from + (to - from)/factor))
    x
  }
  trans_new("squash_axis", trans, inv)
}


theme_bar <- function(base_size = 10, base_family = "serif"){
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      plot.title   = element_text(face="bold", hjust=0.5, size=base_size+1),
      axis.title   = element_text(size=base_size),
      axis.text    = element_text(size=base_size-1),

      axis.line    = element_blank(),
      axis.ticks   = element_blank(),

      panel.grid.major = element_line(color="grey85", linewidth=0.3),
      panel.grid.minor = element_blank(),

      legend.title = element_blank(),
      legend.text  = element_text(size=base_size-1),
      legend.key.width  = unit(1.0, "lines"),
      legend.key.height = unit(1.0, "lines"),

      plot.margin  = margin(6, 6, 6, 6)
    )
}

uni_sd           <- sum(res$esd_wht_uni^2)
rMAS_opth_uni_sd <- sum(res$esd_rMAS_opth_wht_uni^2)
rMAS_xy_uni_sd   <- sum(res$esd_rMAS_xy_wht_uni^2)
mMAS_opth_uni_sd <- sum(res$esd_mMAS_opth_wht_uni^2)
mMAS_xy_uni_sd   <- sum(res$esd_mMAS_xy_wht_uni^2)

sopt_sd           <- sum(res$esd_wht_sopt^2)
rMAS_opth_sopt_sd <- sum(res$esd_rMAS_opth_wht_sopt^2)
rMAS_xy_sopt_sd   <- sum(res$esd_rMAS_xy_wht_sopt^2)
mMAS_opth_sopt_sd <- sum(res$esd_mMAS_opth_wht_sopt^2)
mMAS_xy_sopt_sd   <- sum(res$esd_mMAS_xy_wht_sopt^2)

S <- c("UNI","NSP")

C1 <- c(rMAS_xy_uni_sd,   rMAS_xy_sopt_sd)
C2 <- c(rMAS_opth_uni_sd, rMAS_opth_sopt_sd)
C3 <- c(mMAS_xy_uni_sd,   mMAS_xy_sopt_sd)
C4 <- c(mMAS_opth_uni_sd, mMAS_opth_sopt_sd)
D  <- c(uni_sd, sopt_sd)

dat <- data.frame(S, round(log(D / cbind(C1, C2, C3, C4), 10), 1))
names(dat) <- c("Size","sMAS-SUF","sMAS-OPT","mMAS-SUF","mMAS-OPT")
dat$Size <- factor(dat$Size, levels=c("UNI","NSP"))

dat <- melt(dat, variable.name="Method", value.name="MSE")
dat$Method <- factor(dat$Method, levels=c("sMAS-SUF","sMAS-OPT","mMAS-SUF","mMAS-OPT"))

p1 <- ggplot(dat, aes(x=Size, y=MSE, fill=Method)) +
  geom_col(width=0.60, position=position_dodge(width=0.72)) +
  geom_hline(yintercept=0, linewidth=0.4, linetype=3, color="gray60") +
  geom_text(
    aes(label = sprintf("%.1f", MSE)),
    position = position_dodge(width=0.72),
    vjust = -0.25,
    size = 2.6
  ) +
  scale_fill_viridis_d(begin=0, end=0.85, option="D") +
  scale_y_continuous(
    breaks = seq(0, 2.5, 0.5),
    limits = c(0, 2.5),
    expand = expansion(mult=c(0, 0.08))
  ) +
  labs(x=NULL, y=TeX("$\\log_{10}(MSE\\ ratio)$"), title=NULL) +
  theme_bar() +
  theme(legend.position="right")

p1

ggsave("airline.pdf", p1, width=5.6, height=3.2, units="in")
