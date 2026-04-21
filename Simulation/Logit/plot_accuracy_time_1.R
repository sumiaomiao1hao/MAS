

library(ggplot2)



uni_accu = c(0.66700263, 0.28687541, 0.20019285, 0.08874709, 0.06332860, 0.02823637, 0.02002349)
mMAS_opth_accu = c(0.14282422, 0.03149274, 0.02317721, 0.02022119, 0.02009051)
ds_accu = c(0.18586223, 0.05313790, 0.03985955, 0.02511118, 0.02294636)
cs_accu = c(0.6644961, 0.2831249, 0.2005917, 0.09118394, 0.06605855)

uni_time = c(0.0830, 0.1355, 0.1705, 0.5070, 1.0005, 5.2570, 10.5625)
mMAS_opth_time = c(0.289, 0.4080, 0.4544, 1.0502, 1.9410)
ds_time = c(0.13325, 0.60157, 1.18304, 6.5016, 14.1018)
cs_time = c(4.2384, 4.3086, 4.3718, 4.6226, 5.2204)

cx1 = 0;  cx2 = 20
cy1 = -4; cy2 = 0



df <- rbind(
  data.frame(method="Plain",            time=uni_time,      rmse=uni_accu),
  data.frame(method="Doubly-Sketching",  time=ds_time,       rmse=ds_accu),
  data.frame(method="Coreset",           time=cs_time,       rmse=cs_accu),
  data.frame(method="mMAS-OPT",          time=mMAS_opth_time,rmse=mMAS_opth_accu)
)
df$log_rmse <- log(df$rmse)



method_levels <- c("Plain","Doubly-Sketching","Coreset","mMAS-OPT")
df$method <- factor(df$method, levels = method_levels)

cols <- c(
  "Plain"="#A11201",
  "Doubly-Sketching"="#7CFC00",
  "Coreset"="#9932cc",
  "mMAS-OPT"="#3D358B"
)

shps <- c("Plain"=0, "Doubly-Sketching"=3, "Coreset"=4, "mMAS-OPT"=2)
ltys <- setNames(rep(2, length(method_levels)), method_levels)



theme_jasa_grid <- function(base_size = 11, base_family = "serif"){
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      plot.title = element_text(face="bold", hjust=0.5, size=base_size+2),
      axis.title = element_text(size=base_size+1),
      axis.text  = element_text(size=base_size),
      axis.line  = element_line(size=0.4),
      axis.ticks = element_line(size=0.4),
      panel.grid.major = element_line(color="grey85", size=0.3),
      panel.grid.minor = element_blank(),
      legend.title = element_blank(),
      legend.text  = element_text(size=base_size),
      legend.key.width  = unit(2.2, "lines"),
      legend.key.height = unit(1.0, "lines"),
      plot.margin = margin(6, 6, 6, 6)
    )
}



p <- ggplot(df, aes(time, log_rmse, color=method, shape=method, linetype=method)) +
  geom_line(size=0.6) +
  geom_point(size=2.1, stroke=0.7) +
  geom_hline(yintercept = log(min(uni_accu)), color="gray60", size=0.4) +
  coord_cartesian(xlim=c(cx1,cx2), ylim=c(cy1,cy2)) +
  scale_color_manual(values=cols, breaks=method_levels) +
  scale_shape_manual(values=shps, breaks=method_levels) +
  scale_linetype_manual(values=ltys, breaks=method_levels) +
  labs(title="Logit", x="time (s)", y="log(RMSE)") +
  theme_jasa_grid() +
  theme(legend.position="right")+
  theme(
    axis.line = element_blank()
  )

p

ggsave("logit_time_logRMSE.pdf", p, width = 5, height = 3, units = "in")
