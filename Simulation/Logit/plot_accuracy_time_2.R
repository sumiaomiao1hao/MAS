

library(ggplot2)
library(patchwork)



uni_accu = c(0.66700263, 0.28687541, 0.20019285, 0.08874709, 0.06332860, 0.02823637, 0.02002349)
mMAS_xy_accu = c(0.4938011, 0.2112926, 0.1478458, 0.06757901, 0.04788480, 0.02460330, 0.02005567)
mMAS_opth_accu = c(0.14282422, 0.03149274, 0.02317721, 0.02022119, 0.02009051)
rMAS_xy_accu = c(0.4938011, 0.2112926, 0.1478458, 0.06757901, 0.04788480, 0.02460330, 0.02005567)
rMAS_opth_accu = c(0.14497836, 0.03183306, 0.02329987, 0.02018937, 0.02007419)

uni_time = c(0.0830, 0.1355, 0.1705, 0.5070, 1.0005, 5.2570, 10.5625)
mMAS_xy_time = c(0.167, 0.3040, 0.3650, 0.9846, 1.9164, 9.8786, 18.9910)
mMAS_opth_time = c(0.289, 0.4080, 0.4544, 1.0502, 1.9410)
rMAS_xy_time = c(0.159, 0.2134, 0.2428, 0.7722, 1.4802, 7.5534, 14.5586)
rMAS_opth_time = c(0.265, 0.3860, 0.4270, 0.8640, 1.5306)

sopt_accu = c(0.6279982, 0.2669656, 0.1895590, 0.08426968, 0.06002031, 0.02664803, 0.02005567)
mMAS_sopt_xy_accu = c(0.4685677, 0.1996322, 0.1406997, 0.06326924, 0.04592110, 0.02380774, 0.02005567)
mMAS_sopt_opth_accu = c(0.14088639, 0.03054757, 0.02299636, 0.02022119, 0.02009051)
rMAS_sopt_xy_accu = c(0.4685677, 0.1996322, 0.1406997, 0.06326924, 0.04592110, 0.02380774, 0.02005567)
rMAS_sopt_opth_accu = c(0.14088639, 0.03054757, 0.02299636, 0.02022119, 0.02009051)

sopt_time = c(1.3856, 1.4364, 1.4122, 1.5610, 2.0734, 6.5834, 11.0120)
mMAS_sopt_xy_time = c(1.5328, 1.6240, 1.6296, 2.0538, 3.0420, 11.6802, 19.8144)
mMAS_sopt_opth_time = c(1.6320, 1.7268, 1.7888, 2.1356, 3.0850)
rMAS_sopt_xy_time = c(1.5292, 1.5840, 1.5712, 1.8374, 2.5860, 9.1154, 15.2970)
rMAS_sopt_opth_time = c(1.6356, 1.7018, 1.7406, 1.9070, 2.6308)

cx1 = 0; cx2 = 20
cy1 = -4; cy2 = 0



method_levels <- c("Plain","sMAS-SUF","sMAS-OPT","mMAS-SUF","mMAS-OPT")

cols <- c(
  "Plain"    = "#A11201",
  "sMAS-SUF" = "#FE932A",
  "sMAS-OPT" = "#A4FC3C",
  "mMAS-SUF" = "#1FC9DD",
  "mMAS-OPT" = "#3D358B"
)

shps <- c(
  "Plain"    = 0,
  "sMAS-SUF" = 16,
  "sMAS-OPT" = 17,
  "mMAS-SUF" = 1,
  "mMAS-OPT" = 2
)
ltys <- setNames(rep(2, length(method_levels)), method_levels)


df1 <- rbind(
  data.frame(method="Plain",   time=uni_time,      rmse=uni_accu),
  data.frame(method="sMAS-SUF",time=rMAS_xy_time,  rmse=rMAS_xy_accu),
  data.frame(method="sMAS-OPT",time=rMAS_opth_time,rmse=rMAS_opth_accu),
  data.frame(method="mMAS-SUF",time=mMAS_xy_time,  rmse=mMAS_xy_accu),
  data.frame(method="mMAS-OPT",time=mMAS_opth_time,rmse=mMAS_opth_accu)
)
df1$method <- factor(df1$method, levels=method_levels)
df1$log_rmse <- log(df1$rmse)

df2 <- rbind(
  data.frame(method="Plain",   time=sopt_time,           rmse=sopt_accu),
  data.frame(method="sMAS-SUF",time=rMAS_sopt_xy_time,   rmse=rMAS_sopt_xy_accu),
  data.frame(method="sMAS-OPT",time=rMAS_sopt_opth_time, rmse=rMAS_sopt_opth_accu),
  data.frame(method="mMAS-SUF",time=mMAS_sopt_xy_time,   rmse=mMAS_sopt_xy_accu),
  data.frame(method="mMAS-OPT",time=mMAS_sopt_opth_time, rmse=mMAS_sopt_opth_accu)
)
df2$method <- factor(df2$method, levels=method_levels)
df2$log_rmse <- log(df2$rmse)



theme_jasa <- function(base_size = 11, base_family = "serif"){
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      plot.title   = element_text(face="bold", hjust=0.5, size=base_size+2),
      axis.title   = element_text(size=base_size+1),
      axis.text    = element_text(size=base_size),
      axis.line    = element_line(linewidth=0.4),
      axis.ticks   = element_line(linewidth=0.4),


      panel.grid.major = element_line(
        color = "grey85", linewidth = 0.3
      ),
      panel.grid.minor = element_blank(),

      legend.title = element_blank(),
      legend.text  = element_text(size=base_size),
      legend.key.height = unit(1.0, "lines"),
      legend.key.width  = unit(1.2, "lines"),
      plot.margin  = margin(6, 6, 6, 6)
    )
}




p1 <- ggplot(df1, aes(time, log_rmse, color=method, shape=method)) +
  geom_line(size=0.6, linetype=2) +
  geom_point(size=2.1, stroke=0.7) +
  geom_hline(yintercept=log(min(uni_accu)), color="gray60", size=0.4) +
  coord_cartesian(xlim=c(cx1,cx2), ylim=c(cy1,cy2)) +
  scale_color_manual(values=cols, breaks=method_levels) +
  scale_shape_manual(values=shps, breaks=method_levels) +
  labs(title="UNI", x="time (s)", y="log(RMSE)") +
  theme_jasa() +
  theme(legend.position = "none")

p2 <- ggplot(df2, aes(time, log_rmse, color=method, shape=method)) +
  geom_line(size=0.6, linetype=2) +
  geom_point(size=2.1, stroke=0.7) +
  geom_hline(yintercept=log(min(uni_accu)), color="gray60", size=0.4) +
  coord_cartesian(xlim=c(cx1,cx2), ylim=c(cy1,cy2)) +
  scale_color_manual(values=cols, breaks=method_levels) +
  scale_shape_manual(values=shps, breaks=method_levels) +
  labs(title="NSP", x="time (s)", y=NULL) +
  theme_jasa()



p1 = p1 +
  theme(
    axis.line = element_blank()
  )

p2 = p2 +
  theme(
    axis.line = element_blank()
  )


p = (p1 | p2) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "right",
    legend.key.width  = unit(2.0, "lines"),
    legend.key.height = unit(1.0, "lines")
  )


ggsave("logit_accu_vs_time_uni_nsp.pdf", plot = p, width = 7.25, height = 3.6, units = "in")
