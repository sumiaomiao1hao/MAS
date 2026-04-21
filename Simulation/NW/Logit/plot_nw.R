library(ggplot2)
library(reshape2)
library(latex2exp)
library(patchwork)
library(viridis)

# ===============================
# Data
# ===============================
DATA <- rbind(
  c(0.486, 1.738, 0.030, 0.413, 0.016, 0.289, 0.007, 0.184, 0.005, 0.131),
  c(1.008, 7.553, 0.034, 0.026, 0.017, 0.012, 0.007, 0.006, 0.003, 0.005),
  c(0.458, 0.936, 0.035, 0.054, 0.017, 0.025, 0.007, 0.011, 0.003, 0.007),
  c(0.437, 0.864, 0.035, 0.051, 0.017, 0.024, 0.007, 0.010, 0.003, 0.006)
)

S <- c(100, 1000, 2000)

dat <- data.frame(
  S,
  rbind(t(DATA[, seq(1,6,2)]), t(DATA[, seq(2,6,2)]))
)
names(dat) <- c("Size","Plain","NW","sMAS-OPT","mMAS-OPT")
dat$cri <- factor(c(rep("NB",3), rep("NSE",3)), levels=c("NB","NSE"))

dat <- melt(dat, variable.name="Method", value.name="Res", id=c("Size","cri"))

# ===============================
# Factor levels and shapes
# ===============================
method_levels <- c("Plain","NW","sMAS-OPT","mMAS-OPT")
dat$Method <- factor(dat$Method, levels=method_levels)
shps <- c("Plain"=0, "NW"=16, "sMAS-OPT"=17, "mMAS-OPT"=1)

ylim_list <- list(NB=c(0,2), NSE=c(0,8))


theme_jasa_grid <- function(base_size=11, base_family="serif"){
  theme_classic(base_size=base_size, base_family=base_family) +
    theme(
      plot.title   = element_text(face="bold", hjust=0.5, size=base_size+2),
      axis.title   = element_text(size=base_size+1),
      axis.text    = element_text(size=base_size),
      axis.line    = element_blank(),
      axis.ticks   = element_blank(),
      panel.grid.major = element_line(color="grey85", linewidth=0.3),
      panel.grid.minor = element_blank(),
      legend.title = element_blank(),
      legend.text  = element_text(size=base_size),
      legend.key.width  = unit(2.2, "lines"),
      legend.key.height = unit(1.0, "lines"),
      plot.margin = margin(6,6,6,6)
    )
}

# ===============================
# Panel function
# ===============================
make_panel <- function(cri_name){
  d <- subset(dat, cri==cri_name)
  
  ggplot(d, aes(x=Size, y=Res, color=Method, shape=Method, group=Method)) +
    geom_line(linewidth=0.6, linetype=2) +
    geom_point(size=2.1, stroke=0.7) +
    geom_hline(yintercept=0, linewidth=0.4, linetype=3, color="gray60") +
    coord_cartesian(ylim=ylim_list[[cri_name]]) +
    scale_x_continuous(breaks=c(100,1000,2000)) +
    scale_shape_manual(values=shps, breaks=method_levels) +
    scale_color_viridis_d(begin=0.95, end=0.05, option="H", breaks=method_levels) +
    labs(x=TeX("$n$"), y=NULL, title=cri_name) +
    theme_jasa_grid() +
    theme(legend.position="none")
}

# ===============================
# Panels
# ===============================
a1 <- make_panel("NB")
a2 <- make_panel("NSE")

# ===============================
# Left row label (optional)
# ===============================
row1 <- ggplot() +
  annotate("text", x=1, y=1, label="", angle=90, size=6, family="serif", fontface="bold") +
  theme_void()

# ===============================
# Layout
# ===============================
layoutplot <- "
abbbbcccc
"

plotlist <- list(a=row1, b=a1, c=a2)

p <- wrap_plots(plotlist, guides="collect", nrow=1, design=layoutplot) &
  theme(legend.position="right",
        legend.key.width=unit(2.2,'lines'),
        legend.key.height=unit(1.0,'lines'))

p

ggsave("logit_nw.pdf", p, width=7.25, height=4.2, units="in")