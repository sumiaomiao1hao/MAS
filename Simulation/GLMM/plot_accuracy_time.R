library(ggplot2)
library(patchwork)

uni_accu = c(0.4406353,0.192396,0.1365398)
uni_mMAS_xy_accu = c(0.334605,0.1444256,0.102406)
uni_mMAS_apph_accu = c(0.09028124,0.02852472,0.021162)
uni_rMAS_xy_accu = c(0.3375097,0.1455703,0.1032649)
uni_rMAS_apph_accu = c(0.1297641,0.0511016,0.03681131)

uni_time = c(22.542,105.39,197.82)
uni_mMAS_xy_time = c(24.598,111.868,209.97)
uni_mMAS_apph_time = c(26.732,114.426,213.114)
uni_rMAS_xy_time = c(24.46,111.356,209.088)
uni_rMAS_apph_time = c(32.464,119.308,217.19)

cx1_uni = 10
cx2_uni = 250
cy1 = 0.01
cy2 = 0.5

hline_val <- 0.01352871

method_levels <- c(
  "Plain",
  "sMAS-SUF","sMAS-APP",
  "mMAS-SUF","mMAS-APP"
)

cols <- c(
  "Plain"    = "#A11201",
  "sMAS-SUF" = "#FE932A",
  "sMAS-APP" = "#A4FC3C",
  "mMAS-SUF" = "#1FC9DD",
  "mMAS-APP" = "#3D358B"
)
shps <- c("Plain"=0, "sMAS-SUF"=16, "sMAS-APP"=17, "mMAS-SUF"=1, "mMAS-APP"=2)


ltys <- setNames(rep(5, length(method_levels)), method_levels)

df_uni <- rbind(
  data.frame(panel="UNI", method="Plain",     time=uni_time,           rmse=uni_accu),
  data.frame(panel="UNI", method="mMAS-SUF",  time=uni_mMAS_xy_time,   rmse=uni_mMAS_xy_accu),
  data.frame(panel="UNI", method="mMAS-APP",  time=uni_mMAS_apph_time, rmse=uni_mMAS_apph_accu),
  data.frame(panel="UNI", method="sMAS-SUF",  time=uni_rMAS_xy_time,   rmse=uni_rMAS_xy_accu),
  data.frame(panel="UNI", method="sMAS-APP",  time=uni_rMAS_apph_time, rmse=uni_rMAS_apph_accu)
)
df_uni$method <- factor(df_uni$method, levels = method_levels)

theme_jasa_grid <- function(base_size = 11, base_family = "serif"){
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      plot.title   = element_blank(),
      axis.title   = element_text(size = base_size + 1),
      axis.text    = element_text(size = base_size),
      axis.line    = element_blank(),
      axis.ticks   = element_line(size = 0.4),
      panel.grid.major = element_line(color = "grey85", size = 0.3),
      panel.grid.minor = element_blank(),
      legend.title = element_blank(),
      legend.text  = element_text(size = base_size),
      legend.key.height = unit(1.0, "lines"),
      legend.key.width  = unit(2.2, "lines"),
      plot.margin  = margin(6, 6, 6, 6)
    )
}

p_uni <- ggplot(df_uni, aes(time, rmse, color = method, shape = method)) +
  geom_line(size = 0.6, linetype = 2) +
  geom_point(size = 2.1, stroke = 0.7) +
  geom_hline(yintercept = hline_val, color = "gray60", size = 0.4) +
  coord_cartesian(xlim = c(cx1_uni, cx2_uni), ylim = c(cy1, cy2)) +
  scale_color_manual(values = cols, breaks = method_levels) +
  scale_shape_manual(values = shps, breaks = method_levels) +
  scale_x_continuous(breaks = c(10, 100, 200)) +
  scale_y_continuous(breaks = c(0.01, 0.25, 0.5)) +
  labs(x = "time (s)", y = "RMSE") +
  theme_jasa_grid() +
  theme(
    legend.position = "right",
    legend.key.width = unit(2.0, "lines"),
    legend.key.height = unit(1.0, "lines")
  )

p_uni

ggsave("glmm_accu_vs_time.pdf", plot = p_uni,
       width = 5.8, height = 3.6, units = "in")