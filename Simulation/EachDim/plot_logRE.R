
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
      
      panel.grid.major = element_line(color="grey85"),
      panel.grid.minor = element_blank(),
      
      legend.title = element_blank(),
      legend.text  = element_text(size=base_size-1),
      legend.key.width  = unit(1.0, "lines"),
      legend.key.height = unit(1.0, "lines"),
      
      plot.margin  = margin(6, 6, 6, 6)
    )
}


sd1 <- cbind(
  res_sd$wht_uni,
  res_sd$wht_sopt,
  res_sd$rMAS_xy_wht_uni,
  res_sd$rMAS_opth_wht_uni,
  res_sd$mMAS_xy_wht_uni,
  res_sd$mMAS_opth_wht_uni
)

S <- c("1","2","3","4")

dat <- data.frame(S, log(sd1[,1]^2 / sd1[,-1]^2, 10))
names(dat) <- c("Size","NSP","sMAS-SUF","sMAS-OPT","mMAS-SUF","mMAS-OPT")
dat$Size <- factor(dat$Size, levels=c("1","2","3","4"))

dat <- melt(dat, variable.name="Method", value.name="RE")
dat$Method <- factor(dat$Method, levels=c("NSP","sMAS-SUF","sMAS-OPT","mMAS-SUF","mMAS-OPT"))

## label position: negative below, positive above
dat$lab_vjust <- ifelse(dat$RE < 0, 1.2, -0.25)

# -------------------------------------------------
# Create the bar plot
# -------------------------------------------------
p1 <- ggplot(dat, aes(x=Size, y=RE, fill=Method)) +
  geom_col(width=0.60, position=position_dodge(width=0.72)) +
  geom_hline(yintercept=0, size=0.4, linetype=3, color="gray60") +
  geom_text(
    aes(label=sprintf("%.1f", RE), vjust=lab_vjust),
    position=position_dodge(width=0.72),
    size=2.6
  ) +
  scale_fill_viridis_d(begin=0, end=0.85, option="D") +
  scale_y_continuous(
    breaks=seq(-0.5, 3, 0.5),
    limits=c(-0.5, 3),
    expand=expansion(mult=c(0.02, 0.08))
  ) +
  labs(x=TeX("$j$"), y=TeX("$\\log_{10}(RE)$"), title=NULL) +
  theme_bar() +
  theme(legend.position="right")

p1

# -------------------------------------------------
# Save the figure to a PDF file
# -------------------------------------------------
ggsave("nsp_eachdim.pdf", p1, width=6.8, height=3.2, units="in")
