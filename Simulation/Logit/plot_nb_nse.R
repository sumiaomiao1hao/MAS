library(ggplot2)
library(reshape2)
library(latex2exp)
library(patchwork)

# Plain, sMAS-SUF, sMAS-OPT, mMAS-SUF, mMAS-OPT
# the first 6 rows: NB ("UNI" "UNI" "UNI" "NSP" "NSP" "NSP")
# the last 6 rows: NSE ("UNI" "UNI" "UNI" "NSP" "NSP" "NSP")


DATA <- matrix(c(0.037, 0.070, 0.037, 0.070, 0.037,
                  0.010, 0.015, 0.007, 0.015, 0.007,
                  0.006, 0.008, 0.004, 0.008, 0.004,
                  0.020, 0.070, 0.005, 0.070, 0.005,
                  0.009, 0.015, 0.001, 0.015, 0.001,
                  0.006, 0.008, 0.001, 0.008, 0.001,
                  0.662, 0.489, 0.140, 0.489, 0.138,
                  0.285, 0.211, 0.031, 0.211, 0.031,
                  0.200, 0.148, 0.023, 0.148, 0.023,
                  0.628, 0.465, 0.141, 0.465, 0.136,
                  0.267, 0.199, 0.031, 0.199, 0.030,
                  0.189, 0.141, 0.023, 0.141, 0.023),12,5,byrow = TRUE)

S <- rep(c(1000, 5000, 10000), 2)
dat <- data.frame(S, DATA)
names(dat) <- c("Size","Plain","sMAS-SUF","sMAS-OPT","mMAS-SUF","mMAS-OPT")
dat$h2  <- rep(rep(c("UNI","NSP"), rep(3,2)), 2)
dat$cri <- factor(rep(c("NB","NSE"), rep(6,2)), levels=c("NB","NSE"))

dat <- melt(dat, variable.name="Method", value.name="Res", id=c("Size","h2","cri"))


theme_grid <- function(base_size = 11, base_family = "serif"){
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      plot.title   = element_text(face="bold", hjust=0.5, size=base_size+2),
      axis.title   = element_text(size=base_size+1),
      axis.text    = element_text(size=base_size),

      axis.line    = element_blank(),    # remove black axes
      axis.ticks   = element_blank(),

      panel.grid.major = element_line(color="grey85", linewidth=0.3),
      panel.grid.minor = element_blank(),

      legend.title = element_blank(),
      legend.text  = element_text(size=base_size),
      legend.key.width  = unit(2.2, "lines"),
      legend.key.height = unit(1.0, "lines"),

      plot.margin  = margin(6, 6, 6, 6)
    )
}



method_levels <- c("Plain", "sMAS-SUF","sMAS-OPT","mMAS-SUF","mMAS-OPT")
dat$Method <- factor(dat$Method, levels = method_levels)



shps <- c("Plain"=0, "sMAS-SUF"=16, "sMAS-OPT"=17, "mMAS-SUF"=1, "mMAS-OPT"=2)



make_panel_NB <- function(h2_name, cri_name){
  d <- dat[dat$h2 == h2_name & dat$cri == cri_name, ]

  ggplot(d, aes(x=Size, y=Res, color=Method, shape=Method, group=Method)) +
    geom_line(linewidth=0.6, linetype=2) +
    geom_point(size=2.1, stroke=0.7) +
    geom_hline(yintercept=0, linewidth=0.4, linetype=3, color="gray60") +
    coord_cartesian(ylim=c(0, 0.1)) +
    scale_x_continuous(breaks=c(1000, 5000, 10000)) +
    scale_shape_manual(values=shps, breaks=method_levels) +
    scale_color_viridis_d(begin=0.95, end=0.05, option="H", breaks=method_levels) +
    labs(x=TeX("$n$"), y=NULL, title=cri_name) +
    theme_grid() +
    theme(legend.position="none")
}

make_panel_NSE <- function(h2_name, cri_name){
  d <- dat[dat$h2 == h2_name & dat$cri == cri_name, ]

  ggplot(d, aes(x=Size, y=Res, color=Method, shape=Method, group=Method)) +
    geom_line(linewidth=0.6, linetype=2) +
    geom_point(size=2.1, stroke=0.7) +
    geom_hline(yintercept=0, linewidth=0.4, linetype=3, color="gray60") +
    coord_cartesian(ylim=c(0, 0.8)) +
    scale_x_continuous(breaks=c(1000, 5000, 10000)) +
    scale_shape_manual(values=shps, breaks=method_levels) +
    scale_color_viridis_d(begin=0.95, end=0.05, option="H", breaks=method_levels) +
    labs(x=TeX("$n$"), y=NULL, title=cri_name) +
    theme_grid() +
    theme(legend.position="none")
}

a1 <- make_panel_NB("UNI","NB")
a2 <- make_panel_NSE("UNI","NSE")
b1 <- make_panel_NB("NSP","NB")
b2 <- make_panel_NSE("NSP","NSE")



row1 <- ggplot() +
  annotate("text", x=1, y=1, label="UNI", angle=90, size=6, family="serif", fontface="bold") +
  theme_void()

row2 <- ggplot() +
  annotate("text", x=1, y=1, label="NSP", angle=90, size=6, family="serif", fontface="bold") +
  theme_void()



layoutplot <- "
abbbbcccc
effffhhhh
"

plotlist <- list(a=row1, e=row2, b=a1, c=a2, f=b1, h=b2)

p <- wrap_plots(plotlist, guides="collect", nrow=2, design=layoutplot) &
  theme(
    legend.position="right",
    legend.key.width  = unit(2.2, "lines"),
    legend.key.height = unit(1.0, "lines")
  )

p


ggsave("logit_nb_nse.pdf", p, width=7.25, height=4.2, units="in")
