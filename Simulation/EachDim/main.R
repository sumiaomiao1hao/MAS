
rm(list = ls())
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

tmp = proc.time()
source("functions.R")

# ================================
# Define simulation function
# ================================

my_fun <- function(sim) {
  set.seed(sim)

  # -----------------------------
  # Generate Data
  # -----------------------------

  X = matrix(NA, N, dx)
  X[,1] = rep(1,N)
  X[,2] = 0.1*runif(N,-1/2,1/2)
  X[,3] = 15*exp(-5*X[,2]^2)*runif(N,-1/2,1/2)

  alpha = theta0[1]
  beta = theta0[2:(dx+1)]
  gamma = beta/(-alpha)

  Y = rweibull(N, alpha, 1)*exp(X%*%gamma)

  start_theta =c(3, rep(0,dx))

  # -----------------------------
  # Draw pilot subsample for initial parameter estimation
  # -----------------------------

  tmp = proc.time()

  uni_0 = rep(n0/N,N)
  I_0 <- rbinom(1:N, 1, uni_0)
  id_0 = as.logical(I_0)
  Xsub_0 <- X[id_0,]
  Ysub_0 <- Y[id_0]
  UNIsub_0 = uni_0[id_0]

  time_sample_uni0 = proc.time()-tmp

  tmp = proc.time()
  theta_init = getMLE_wht_Weibull(Xsub_0, Ysub_0, UNIsub_0, start_theta)
  time_est_uni0 = proc.time()-tmp

  # -----------------------------
  # Uniform subsampling: select each observation with equal probability
  # -----------------------------

  tmp = proc.time()

  uni = rep(n/N,N)
  I <- rbinom(1:N, 1, uni)
  id_uni = as.logical(I)
  Xsub_uni <- X[id_uni,]
  Ysub_uni <- Y[id_uni]
  UNIsub = uni[id_uni]
  time_sample_uni = proc.time()-tmp

  # -----------------------------
  # Compute optimal subsampling probabilities (SOPT) using pilot subsample
  # -----------------------------

  tmp = proc.time()

  alpha_init = theta_init[1]
  beta_init = theta_init[-1]
  G_11 = sum(as.vector((-1/(alpha_init^2)-exp(Xsub_0%*%beta_init)
                        *(Ysub_0^(alpha_init))*((log(Ysub_0))^2))))/n0
  G_12 = colSums(as.vector(-(Ysub_0^(alpha_init))*log(Ysub_0)*exp(Xsub_0%*%beta_init))*Xsub_0)/n0
  G_13 = G_12
  G_14 = (t(as.vector(((-Ysub_0^(alpha_init))*exp(Xsub_0%*%beta_init)))*Xsub_0)%*%Xsub_0)/n0
  G_1 = rbind(c(G_11,G_12),cbind(G_13,G_14))

  g1_alpha_0 = as.vector((1/alpha_init+log(Ysub_0)-((Ysub_0^alpha_init)*log(Ysub_0))*exp(Xsub_0%*%beta_init)))
  g1_beta_0 = as.vector((1-(Ysub_0^(alpha_init))*exp(Xsub_0%*%beta_init)))*Xsub_0

  psi_0 = cbind(g1_alpha_0,g1_beta_0)
  hs_0 = ginv(G_1)%*%t(psi_0)

  ls_0 = sqrt(colSums(hs_0^2))
  ls_0[ls_0>100] = 100
  c_s = uniroot(function(c) mean(as.numeric(ls_0>c)+c^(-1)*ls_0*as.numeric(ls_0<c))-n/N, c(10^(-50),5000000),tol =10^(-30))$root

  g1_alpha = as.vector((1/alpha_init+log(Y)-((Y^alpha_init)*log(Y))*exp(X%*%beta_init)))
  g1_beta = as.vector((1-(Y^(alpha_init))*exp(X%*%beta_init)))*X

  psi = cbind(g1_alpha,g1_beta)
  hs = ginv(G_1)%*%t(psi)
  ls = sqrt(colSums(hs^2))
  ls[ls>100] = 100
  sopt = as.numeric(ls>c_s)+c_s^(-1)*ls*as.numeric(ls<=c_s)

  R_s <- rbinom(1:N, 1, sopt)
  id_s = as.logical(R_s)
  Xsub_sopt <- X[id_s,]
  Ysub_sopt <- Y[id_s]
  SOPTsub = sopt[id_s]

  time_sample_sopt = proc.time()-tmp

  # -----------------------------
  # Calculate each estimator
  # -----------------------------

  tmp = proc.time()
  theta_wht_uni = getMLE_wht_Weibull(Xsub_uni, Ysub_uni, UNIsub, start_theta)
  time_wht_est_uni = proc.time()-tmp

  tmp = proc.time()
  theta_wht_sopt = getMLE_wht_Weibull(Xsub_sopt, Ysub_sopt, SOPTsub, start_theta)
  time_wht_est_sopt = proc.time()-tmp

  tmp = proc.time()
  theta_mMAS_opth_wht_uni = getGMM_mMAS_opth_wht_Weibull(Xsub_uni, X, Ysub_uni, Y, UNIsub, theta_wht_uni)
  time_mMAS_opth_wht_est_uni = proc.time()-tmp

  tmp = proc.time()
  theta_mMAS_opth_wht_sopt = getGMM_mMAS_opth_wht_Weibull(Xsub_sopt, X, Ysub_sopt, Y, SOPTsub, theta_wht_sopt)
  time_mMAS_opth_wht_est_sopt = proc.time()-tmp

  tmp = proc.time()
  theta_mMAS_xy_wht_uni = getGMM_mMAS_xy_wht_Weibull(Xsub_uni, X, Ysub_uni, Y, UNIsub, theta_wht_uni)
  time_mMAS_xy_wht_est_uni = proc.time()-tmp

  tmp = proc.time()
  theta_mMAS_xy_wht_sopt = getGMM_mMAS_xy_wht_Weibull(Xsub_sopt, X, Ysub_sopt, Y, SOPTsub, theta_wht_sopt)
  time_mMAS_xy_wht_est_sopt = proc.time()-tmp

  tmp = proc.time()
  theta_rMAS_opth_wht_uni = getGMM_rMAS_opth_wht_Weibull(Xsub_uni, X, Ysub_uni, Y, UNIsub, theta_wht_uni)
  time_rMAS_opth_wht_est_uni = proc.time()-tmp

  tmp = proc.time()
  theta_rMAS_opth_wht_sopt = getGMM_rMAS_opth_wht_Weibull(Xsub_sopt, X, Ysub_sopt, Y, SOPTsub, theta_wht_sopt)
  time_rMAS_opth_wht_est_sopt = proc.time()-tmp

  tmp = proc.time()
  theta_rMAS_xy_wht_uni = getGMM_rMAS_xy_wht_Weibull(Xsub_uni, X, Ysub_uni, Y, UNIsub, theta_wht_uni)
  time_rMAS_xy_wht_est_uni = proc.time()-tmp

  tmp = proc.time()
  theta_rMAS_xy_wht_sopt = getGMM_rMAS_xy_wht_Weibull(Xsub_sopt, X, Ysub_sopt, Y, SOPTsub, theta_wht_sopt)
  time_rMAS_xy_wht_est_sopt = proc.time()-tmp

  # -----------------------------
  # Record computation time for each estimator
  # -----------------------------

  time_wht_uni = time_sample_uni[[3]] + time_wht_est_uni[[3]]
  time_wht_sopt = time_sample_uni0[[3]]+time_est_uni0[[3]]+time_sample_sopt[[3]]+time_wht_est_sopt[[3]]
  time_mMAS_opth_wht_uni = time_sample_uni0[[3]]+time_est_uni0[[3]] + time_sample_uni[[3]] + time_wht_est_uni[[3]] + time_mMAS_opth_wht_est_uni[[3]]
  time_mMAS_opth_wht_sopt = time_sample_uni0[[3]]+time_est_uni0[[3]]+time_sample_sopt[[3]]+time_wht_est_sopt[[3]] + +time_mMAS_opth_wht_est_sopt[[3]]
  time_mMAS_xy_wht_uni = time_sample_uni0[[3]]+time_est_uni0[[3]] + time_sample_uni[[3]] + time_wht_est_uni[[3]] + time_mMAS_xy_wht_est_uni[[3]]
  time_mMAS_xy_wht_sopt = time_sample_uni0[[3]]+time_est_uni0[[3]]+time_sample_sopt[[3]]+time_wht_est_sopt[[3]] + +time_mMAS_xy_wht_est_sopt[[3]]
  time_rMAS_opth_wht_uni = time_sample_uni0[[3]]+time_est_uni0[[3]] + time_sample_uni[[3]] + time_wht_est_uni[[3]] + time_rMAS_opth_wht_est_uni[[3]]
  time_rMAS_opth_wht_sopt = time_sample_uni0[[3]]+time_est_uni0[[3]]+time_sample_sopt[[3]]+time_wht_est_sopt[[3]] + +time_rMAS_opth_wht_est_sopt[[3]]
  time_rMAS_xy_wht_uni = time_sample_uni0[[3]]+time_est_uni0[[3]] + time_sample_uni[[3]] + time_wht_est_uni[[3]] + time_rMAS_xy_wht_est_uni[[3]]
  time_rMAS_xy_wht_sopt = time_sample_uni0[[3]]+time_est_uni0[[3]]+time_sample_sopt[[3]]+time_wht_est_sopt[[3]] + +time_rMAS_xy_wht_est_sopt[[3]]


  res = list(wht_uni = theta_wht_uni,
             wht_sopt = theta_wht_sopt,
             mMAS_opth_wht_uni = theta_mMAS_opth_wht_uni,
             mMAS_xy_wht_uni = theta_mMAS_xy_wht_uni,
             mMAS_opth_wht_sopt = theta_mMAS_opth_wht_sopt,
             mMAS_xy_wht_sopt = theta_mMAS_xy_wht_sopt,
             rMAS_opth_wht_uni = theta_rMAS_opth_wht_uni,
             rMAS_xy_wht_uni = theta_rMAS_xy_wht_uni,
             rMAS_opth_wht_sopt = theta_rMAS_opth_wht_sopt,
             rMAS_xy_wht_sopt = theta_rMAS_xy_wht_sopt,
             time_wht_uni = time_wht_uni,
             time_wht_sopt= time_wht_sopt,
             time_mMAS_opth_wht_uni = time_mMAS_opth_wht_uni,
             time_mMAS_xy_wht_uni = time_mMAS_xy_wht_uni,
             time_mMAS_opth_wht_sopt = time_mMAS_opth_wht_sopt,
             time_mMAS_xy_wht_sopt = time_mMAS_xy_wht_sopt,
             time_rMAS_opth_wht_uni = time_rMAS_opth_wht_uni,
             time_rMAS_xy_wht_uni = time_rMAS_xy_wht_uni,
             time_rMAS_opth_wht_sopt = time_rMAS_opth_wht_sopt,
             time_rMAS_xy_wht_sopt = time_rMAS_xy_wht_sopt)

  return(res)
}


# ================================
# Simulation setup
# ================================

N = 1e6
nseq = 1000
n0 = 100
dx = 3
rho = 0
simulation = 1000

setting <- list(N = N, n = nseq, n0 = n0, dx = dx, simul = simulation)
print(setting)

# -----------------------------
# True parameters
# -----------------------------

alpha = 0.5
beta = c(0,rep(0.2,dx-1))
theta0 = c(alpha, beta)

# -----------------------------

dim_theta = length(theta0)
Res_wht_uni = array(NA, c(length(nseq), simulation, dim_theta))
Res_wht_sopt = array(NA, c(length(nseq), simulation, dim_theta))
Res_mMAS_opth_wht_uni = array(NA, c(length(nseq), simulation, dim_theta))
Res_mMAS_xy_wht_uni = array(NA, c(length(nseq), simulation, dim_theta))
Res_mMAS_opth_wht_sopt = array(NA, c(length(nseq), simulation, dim_theta))
Res_mMAS_xy_wht_sopt = array(NA, c(length(nseq), simulation, dim_theta))
Res_rMAS_opth_wht_uni = array(NA, c(length(nseq), simulation, dim_theta))
Res_rMAS_xy_wht_uni = array(NA, c(length(nseq), simulation, dim_theta))
Res_rMAS_opth_wht_sopt = array(NA, c(length(nseq), simulation, dim_theta))
Res_rMAS_xy_wht_sopt = array(NA, c(length(nseq), simulation, dim_theta))


wht_uni_bias = array(NA, c(length(nseq), dim_theta))
wht_uni_sd = array(NA, c(length(nseq), dim_theta))
wht_uni_rmse = array(NA, c(length(nseq), dim_theta))

wht_sopt_bias = array(NA, c(length(nseq), dim_theta))
wht_sopt_sd = array(NA, c(length(nseq), dim_theta))
wht_sopt_rmse = array(NA, c(length(nseq), dim_theta))

mMAS_opth_wht_uni_bias = array(NA, c(length(nseq), dim_theta))
mMAS_opth_wht_uni_sd = array(NA, c(length(nseq), dim_theta))
mMAS_opth_wht_uni_rmse = array(NA, c(length(nseq), dim_theta))
mMAS_xy_wht_uni_bias = array(NA, c(length(nseq), dim_theta))
mMAS_xy_wht_uni_sd = array(NA, c(length(nseq), dim_theta))
mMAS_xy_wht_uni_rmse = array(NA, c(length(nseq), dim_theta))

mMAS_opth_wht_sopt_bias = array(NA, c(length(nseq), dim_theta))
mMAS_opth_wht_sopt_sd = array(NA, c(length(nseq), dim_theta))
mMAS_opth_wht_sopt_rmse = array(NA, c(length(nseq), dim_theta))
mMAS_xy_wht_sopt_bias = array(NA, c(length(nseq), dim_theta))
mMAS_xy_wht_sopt_sd = array(NA, c(length(nseq), dim_theta))
mMAS_xy_wht_sopt_rmse = array(NA, c(length(nseq), dim_theta))

rMAS_opth_wht_uni_bias = array(NA, c(length(nseq), dim_theta))
rMAS_opth_wht_uni_sd = array(NA, c(length(nseq), dim_theta))
rMAS_opth_wht_uni_rmse = array(NA, c(length(nseq), dim_theta))
rMAS_xy_wht_uni_bias = array(NA, c(length(nseq), dim_theta))
rMAS_xy_wht_uni_sd = array(NA, c(length(nseq), dim_theta))
rMAS_xy_wht_uni_rmse = array(NA, c(length(nseq), dim_theta))

rMAS_opth_wht_sopt_bias = array(NA, c(length(nseq), dim_theta))
rMAS_opth_wht_sopt_sd = array(NA, c(length(nseq), dim_theta))
rMAS_opth_wht_sopt_rmse = array(NA, c(length(nseq), dim_theta))
rMAS_xy_wht_sopt_bias = array(NA, c(length(nseq), dim_theta))
rMAS_xy_wht_sopt_sd = array(NA, c(length(nseq), dim_theta))
rMAS_xy_wht_sopt_rmse = array(NA, c(length(nseq), dim_theta))

Res_time_wht_uni = array(NA, c(length(nseq), simulation))
Res_time_wht_sopt = array(NA, c(length(nseq), simulation))
Res_time_mMAS_opth_wht_uni = array(NA, c(length(nseq), simulation))
Res_time_mMAS_xy_wht_uni = array(NA, c(length(nseq), simulation))
Res_time_mMAS_opth_wht_sopt = array(NA, c(length(nseq), simulation))
Res_time_mMAS_xy_wht_sopt = array(NA, c(length(nseq), simulation))
Res_time_rMAS_opth_wht_uni = array(NA, c(length(nseq), simulation))
Res_time_rMAS_xy_wht_uni = array(NA, c(length(nseq), simulation))
Res_time_rMAS_opth_wht_sopt = array(NA, c(length(nseq), simulation))
Res_time_rMAS_xy_wht_sopt = array(NA, c(length(nseq), simulation))

wht_uni_time = rep(NA, length(nseq))
wht_sopt_time = rep(NA, length(nseq))
mMAS_opth_wht_uni_time = rep(NA, length(nseq))
mMAS_xy_wht_uni_time = rep(NA, length(nseq))
mMAS_opth_wht_sopt_time = rep(NA, length(nseq))
mMAS_xy_wht_sopt_time = rep(NA, length(nseq))
rMAS_opth_wht_uni_time = rep(NA, length(nseq))
rMAS_xy_wht_uni_time = rep(NA, length(nseq))
rMAS_opth_wht_sopt_time = rep(NA, length(nseq))
rMAS_xy_wht_sopt_time = rep(NA, length(nseq))


for (k in 1:length(nseq)) {
  n = nseq[k]

  cl <<- parallel::makeCluster(50, setup_strategy = "sequential")
  parallel::clusterExport(cl, c("N","n","dx", "rho", "theta0","n0"))
  parallel::clusterEvalQ(cl,source("Functions.R"))
  Res = parallel::parLapply(cl, 1:simulation, my_fun)
  parallel::stopCluster(cl)

  for (i in 1:simulation) {

    Res_wht_uni[k,i,] = Res[[i]]$wht_uni
    Res_wht_sopt[k,i,] = Res[[i]]$wht_sopt
    Res_mMAS_opth_wht_uni[k,i,] = Res[[i]]$mMAS_opth_wht_uni
    Res_mMAS_xy_wht_uni[k,i,] = Res[[i]]$mMAS_xy_wht_uni
    Res_mMAS_opth_wht_sopt[k,i,] = Res[[i]]$mMAS_opth_wht_sopt
    Res_mMAS_xy_wht_sopt[k,i,] = Res[[i]]$mMAS_xy_wht_sopt
    Res_rMAS_opth_wht_uni[k,i,] = Res[[i]]$rMAS_opth_wht_uni
    Res_rMAS_xy_wht_uni[k,i,] = Res[[i]]$rMAS_xy_wht_uni
    Res_rMAS_opth_wht_sopt[k,i,] = Res[[i]]$rMAS_opth_wht_sopt
    Res_rMAS_xy_wht_sopt[k,i,] = Res[[i]]$rMAS_xy_wht_sopt

    Res_time_wht_uni[k,i] = Res[[i]]$time_wht_uni
    Res_time_wht_sopt[k,i] = Res[[i]]$time_wht_sopt
    Res_time_mMAS_opth_wht_uni[k,i] = Res[[i]]$time_mMAS_opth_wht_uni
    Res_time_mMAS_xy_wht_uni[k,i] = Res[[i]]$time_mMAS_xy_wht_uni
    Res_time_mMAS_opth_wht_sopt[k,i] = Res[[i]]$time_mMAS_opth_wht_sopt
    Res_time_mMAS_xy_wht_sopt[k,i] = Res[[i]]$time_mMAS_xy_wht_sopt
    Res_time_rMAS_opth_wht_uni[k,i] = Res[[i]]$time_rMAS_opth_wht_uni
    Res_time_rMAS_xy_wht_uni[k,i] = Res[[i]]$time_rMAS_xy_wht_uni
    Res_time_rMAS_opth_wht_sopt[k,i] = Res[[i]]$time_rMAS_opth_wht_sopt
    Res_time_rMAS_xy_wht_sopt[k,i] = Res[[i]]$time_rMAS_xy_wht_sopt
  }

  wht_uni_bias[k,] = colMeans(Res_wht_uni[k,,])-theta0
  wht_uni_sd[k,] = sqrt(colMeans((Res_wht_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_wht_uni[k,,])))^2))
  wht_uni_rmse[k,] = sqrt(colMeans((Res_wht_uni[k,,]-rep(1,simulation)%*%t(theta0))^2))

  wht_sopt_bias[k,] = colMeans(Res_wht_sopt[k,,])-theta0
  wht_sopt_sd[k,] = sqrt(colMeans((Res_wht_sopt[k,,]-rep(1,simulation)%*%t(colMeans(Res_wht_sopt[k,,])))^2))
  wht_sopt_rmse[k,] = sqrt(colMeans((Res_wht_sopt[k,,]-rep(1,simulation)%*%t(theta0))^2))

  mMAS_opth_wht_uni_bias[k,] = colMeans(Res_mMAS_opth_wht_uni[k,,])-theta0
  mMAS_opth_wht_uni_sd[k,] = sqrt(colMeans((Res_mMAS_opth_wht_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_mMAS_opth_wht_uni[k,,])))^2))
  mMAS_opth_wht_uni_rmse[k,] = sqrt(colMeans((Res_mMAS_opth_wht_uni[k,,]-rep(1,simulation)%*%t(theta0))^2))
  mMAS_xy_wht_uni_bias[k,] = colMeans(Res_mMAS_xy_wht_uni[k,,])-theta0
  mMAS_xy_wht_uni_sd[k,] = sqrt(colMeans((Res_mMAS_xy_wht_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_mMAS_xy_wht_uni[k,,])))^2))
  mMAS_xy_wht_uni_rmse[k,] = sqrt(colMeans((Res_mMAS_xy_wht_uni[k,,]-rep(1,simulation)%*%t(theta0))^2))

  mMAS_opth_wht_sopt_bias[k,] = colMeans(Res_mMAS_opth_wht_sopt[k,,])-theta0
  mMAS_opth_wht_sopt_sd[k,] = sqrt(colMeans((Res_mMAS_opth_wht_sopt[k,,]-rep(1,simulation)%*%t(colMeans(Res_mMAS_opth_wht_sopt[k,,])))^2))
  mMAS_opth_wht_sopt_rmse[k,] = sqrt(colMeans((Res_mMAS_opth_wht_sopt[k,,]-rep(1,simulation)%*%t(theta0))^2))
  mMAS_xy_wht_sopt_bias[k,] = colMeans(Res_mMAS_xy_wht_sopt[k,,])-theta0
  mMAS_xy_wht_sopt_sd[k,] = sqrt(colMeans((Res_mMAS_xy_wht_sopt[k,,]-rep(1,simulation)%*%t(colMeans(Res_mMAS_xy_wht_sopt[k,,])))^2))
  mMAS_xy_wht_sopt_rmse[k,] = sqrt(colMeans((Res_mMAS_xy_wht_sopt[k,,]-rep(1,simulation)%*%t(theta0))^2))

  rMAS_opth_wht_uni_bias[k,] = colMeans(Res_rMAS_opth_wht_uni[k,,])-theta0
  rMAS_opth_wht_uni_sd[k,] = sqrt(colMeans((Res_rMAS_opth_wht_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_rMAS_opth_wht_uni[k,,])))^2))
  rMAS_opth_wht_uni_rmse[k,] = sqrt(colMeans((Res_rMAS_opth_wht_uni[k,,]-rep(1,simulation)%*%t(theta0))^2))
  rMAS_xy_wht_uni_bias[k,] = colMeans(Res_rMAS_xy_wht_uni[k,,])-theta0
  rMAS_xy_wht_uni_sd[k,] = sqrt(colMeans((Res_rMAS_xy_wht_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_rMAS_xy_wht_uni[k,,])))^2))
  rMAS_xy_wht_uni_rmse[k,] = sqrt(colMeans((Res_rMAS_xy_wht_uni[k,,]-rep(1,simulation)%*%t(theta0))^2))

  rMAS_opth_wht_sopt_bias[k,] = colMeans(Res_rMAS_opth_wht_sopt[k,,])-theta0
  rMAS_opth_wht_sopt_sd[k,] = sqrt(colMeans((Res_rMAS_opth_wht_sopt[k,,]-rep(1,simulation)%*%t(colMeans(Res_rMAS_opth_wht_sopt[k,,])))^2))
  rMAS_opth_wht_sopt_rmse[k,] = sqrt(colMeans((Res_rMAS_opth_wht_sopt[k,,]-rep(1,simulation)%*%t(theta0))^2))
  rMAS_xy_wht_sopt_bias[k,] = colMeans(Res_rMAS_xy_wht_sopt[k,,])-theta0
  rMAS_xy_wht_sopt_sd[k,] = sqrt(colMeans((Res_rMAS_xy_wht_sopt[k,,]-rep(1,simulation)%*%t(colMeans(Res_rMAS_xy_wht_sopt[k,,])))^2))
  rMAS_xy_wht_sopt_rmse[k,] = sqrt(colMeans((Res_rMAS_xy_wht_sopt[k,,]-rep(1,simulation)%*%t(theta0))^2))


  print("Bias of each dimension")
  res_bias = data.frame(wht_uni=round(wht_uni_bias[k,],3),
                        mMAS_xy_wht_uni=round(mMAS_xy_wht_uni_bias[k,],3),
                        mMAS_opth_wht_uni=round(mMAS_opth_wht_uni_bias[k,],3),
                        rMAS_xy_wht_uni=round(rMAS_xy_wht_uni_bias[k,],3),
                        rMAS_opth_wht_uni=round(rMAS_opth_wht_uni_bias[k,],3),
                        wht_sopt=round(wht_sopt_bias[k,],3),
                        mMAS_xy_wht_sopt=round(mMAS_xy_wht_sopt_bias[k,],3),
                        mMAS_opth_wht_sopt=round(mMAS_opth_wht_sopt_bias[k,],3),
                        rMAS_xy_wht_sopt=round(rMAS_xy_wht_sopt_bias[k,],3),
                        rMAS_opth_wht_sopt=round(rMAS_opth_wht_sopt_bias[k,],3))
  print(res_bias)

  print("SD of each dimension")
  res_sd = data.frame(wht_uni=round(wht_uni_sd[k,],3),
                      mMAS_xy_wht_uni=round(mMAS_xy_wht_uni_sd[k,],3),
                      mMAS_opth_wht_uni=round(mMAS_opth_wht_uni_sd[k,],3),
                      rMAS_xy_wht_uni=round(rMAS_xy_wht_uni_sd[k,],3),
                      rMAS_opth_wht_uni=round(rMAS_opth_wht_uni_sd[k,],3),
                      wht_sopt=round(wht_sopt_sd[k,],3),
                      mMAS_xy_wht_sopt=round(mMAS_xy_wht_sopt_sd[k,],3),
                      mMAS_opth_wht_sopt=round(mMAS_opth_wht_sopt_sd[k,],3),
                      rMAS_xy_wht_sopt=round(rMAS_xy_wht_sopt_sd[k,],3),
                      rMAS_opth_wht_sopt=round(rMAS_opth_wht_sopt_sd[k,],3))
  print(res_sd)

  wht_uni_time[k] = mean(Res_time_wht_uni[k,])
  wht_sopt_time[k] = mean(Res_time_wht_sopt[k,])
  mMAS_opth_wht_uni_time[k] = mean(Res_time_mMAS_opth_wht_uni[k,])
  mMAS_xy_wht_uni_time[k] = mean(Res_time_mMAS_xy_wht_uni[k,])
  mMAS_opth_wht_sopt_time[k] = mean(Res_time_mMAS_opth_wht_sopt[k,])
  mMAS_xy_wht_sopt_time[k] = mean(Res_time_mMAS_xy_wht_sopt[k,])
  rMAS_opth_wht_uni_time[k] = mean(Res_time_rMAS_opth_wht_uni[k,])
  rMAS_xy_wht_uni_time[k] = mean(Res_time_rMAS_xy_wht_uni[k,])
  rMAS_opth_wht_sopt_time[k] = mean(Res_time_rMAS_opth_wht_sopt[k,])
  rMAS_xy_wht_sopt_time[k] = mean(Res_time_rMAS_xy_wht_sopt[k,])

  res.time <- data.frame(tuni = wht_uni_time[k],
                         mMAS_xy_tuni = mMAS_xy_wht_uni_time[k],
                         mMAS_opth_tuni = mMAS_opth_wht_uni_time[k],
                         rMAS_xy_tuni = rMAS_xy_wht_uni_time[k],
                         rMAS_opth_tuni = rMAS_opth_wht_uni_time[k],
                         wht_tsopt = wht_sopt_time[k],
                         mMAS_xy_twht_sopt = mMAS_xy_wht_sopt_time[k],
                         mMAS_opth_twht_sopt = mMAS_opth_wht_sopt_time[k],
                         rMAS_xy_twht_sopt = rMAS_xy_wht_sopt_time[k],
                         rMAS_opth_twht_sopt = rMAS_opth_wht_sopt_time[k])
  print("time of each estimator")
  print(round(res.time,3))

}

time_ignore = proc.time()-tmp

print(time_ignore)
