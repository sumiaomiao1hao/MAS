rm(list = ls())
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
tmp = proc.time()
library("Rcpp")
sourceCpp("sketching.cpp")
source("functions.R")
library(DIRECT)
library(fastGHQuad)

sketch_fun <- function(sim) {
  set.seed(sim)

  Xi = matrix(NA,N,dx-1)
  for(i in 1:(dx-1)){
    Xi[,i] = runif(N, -1, 1)
  }
  A = matrix(rep(c(1,rho, rep(0, dx-2)), dx)[1:(dx-1)^2], dx-1)

  X = matrix(NA, N, dx)
  X[,1] = rep(1,N)
  X[,2:dx] = Xi%*%A

  fmodel = exp(X%*%theta0)/(1+exp(X%*%theta0))
  Y = as.numeric(fmodel>runif(N,0,1))

  start_theta = rep(0,dx)

  tmp = proc.time()
  theta_ds <- Double_Sketch_Binomial_Logit(X, Y, start_theta, m = round(n/10), k = round(n/20))$beta
  time_ds = proc.time() - tmp

  res = list(ds = theta_ds,
             tds = time_ds[[3]])

  return(res)
}

my_fun <- function(sim) {
  set.seed(sim)

  Xi = matrix(NA,N,dx-1)
  for(i in 1:(dx-1)){
    Xi[,i] = runif(N, -1, 1)
  }
  A = matrix(rep(c(1,rho, rep(0, dx-2)), dx)[1:(dx-1)^2], dx-1)

  X = matrix(NA, N, dx)
  X[,1] = rep(1,N)
  X[,2:dx] = Xi%*%A


  fmodel = exp(X%*%theta0)/(1+exp(X%*%theta0))
  Y = as.numeric(fmodel>runif(N,0,1))

  start_theta = rep(0,dx)

  ##############################################################


  if(k == 1){
    tmp = proc.time()
    theta_whole = theta0#getMLE_whole_Logit(X, Y, start_theta)
    time_whole = proc.time()-tmp
  }
  if(k > 1){
    tmp = proc.time()
    theta_whole = theta0
    time_whole = proc.time()-tmp
  }


  ###### Pilot sample ############
  tmp = proc.time()

  uni_0 = rep(n0/N,N)
  I_0 <- rbinom(1:N, 1, uni_0)
  id_0 = as.logical(I_0)
  Xsub_0 <- X[id_0,]
  Ysub_0 <- Y[id_0]
  UNIsub_0 = uni_0[id_0]

  time_sample_uni0 = proc.time()-tmp

  tmp = proc.time()
  theta_init = getMLE_wht_Logit(Xsub_0, Ysub_0, UNIsub_0, start_theta)
  time_est_uni0 = proc.time()-tmp

  ############## Sampling Probability: UNI ################
  tmp = proc.time()

  uni = rep(n/N,N)
  I <- rbinom(1:N, 1, uni)
  id_uni = as.logical(I)
  Xsub_uni <- X[id_uni,]
  Ysub_uni <- Y[id_uni]
  UNIsub = uni[id_uni]
  time_sample_uni = proc.time()-tmp

  ################## Sampling Probability: SOPT ################################
  tmp = proc.time()

  # G_1 = as.matrix(t(as.vector(exp(Xsub_0%*%theta_init)/((1+exp(Xsub_0%*%theta_init))^2))*Xsub_0)%*%Xsub_0, dx, dx)/n0
  # psi_0 = as.vector(Ysub_0-exp(Xsub_0%*%theta_init)/(1+exp(Xsub_0%*%theta_init)))*Xsub_0
  # hs_0 = ginv(G_1)%*%t(psi_0)
  #
  # ls_0 = sqrt(colSums(hs_0^2))
  # ls_0[ls_0>100] = 100
  # c_s = uniroot(function(c) mean(as.numeric(ls_0>c)+c^(-1)*ls_0*as.numeric(ls_0<c))-n/N, c(10^(-200),5e10),tol =10^(-30))$root
  #
  # psi = as.vector(Y-exp(X%*%theta_init)/(1+exp(X%*%theta_init)))*X
  # hs = ginv(G_1)%*%t(psi)
  # ls = sqrt(colSums(hs^2))
  # ls[ls>100] = 100
  # sopt = as.numeric(ls>c_s)+c_s^(-1)*ls*as.numeric(ls<=c_s)
  #
  # R_s <- rbinom(1:N, 1, sopt)
  # id_s = as.logical(R_s)
  # Xsub_sopt <- X[id_s,]
  # Ysub_sopt <- Y[id_s]
  # SOPTsub = sopt[id_s]
  time_sample_sopt = proc.time()-tmp

  ##############################################################
  tmp = proc.time()
  theta_wht_uni = getMLE_wht_Logit(Xsub_uni, Ysub_uni, UNIsub, start_theta)
  time_wht_est_uni = proc.time()-tmp

  time_wht_uni = time_sample_uni + time_wht_est_uni

  tmp = proc.time()
  theta_wht_sopt = theta0#getMLE_wht_Logit(Xsub_sopt, Ysub_sopt, SOPTsub, start_theta)
  time_wht_est_sopt = proc.time()-tmp

  time_wht_sopt = time_sample_uni0 + time_est_uni0 + time_sample_sopt + time_wht_est_sopt

  tmp = proc.time()
  theta_mMAS_opth_wht_uni = getGMM_mMAS_opth_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, id_uni, theta_wht_uni)
  time_mMAS_opth_wht_est_uni = proc.time()-tmp

  time_mMAS_opth_uni = time_wht_uni + time_mMAS_opth_wht_est_uni

  tmp = proc.time()
  theta_mMAS_opth_wht_sopt = theta0#getGMM_mMAS_opth_wht_Logit(Xsub_sopt, X, Ysub_sopt, Y, SOPTsub, id_s, theta_wht_sopt)
  time_mMAS_opth_wht_est_sopt = proc.time()-tmp

  time_mMAS_opth_sopt = time_wht_sopt + time_mMAS_opth_wht_est_sopt

  tmp = proc.time()
  theta_mMAS_xy_wht_uni = getGMM_mMAS_xy_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, id_uni, theta_wht_uni)
  time_mMAS_xy_wht_est_uni = proc.time()-tmp

  time_mMAS_xy_uni = time_wht_uni + time_mMAS_xy_wht_est_uni

  tmp = proc.time()
  theta_mMAS_xy_wht_sopt = theta0#getGMM_mMAS_xy_wht_Logit(Xsub_sopt, X, Ysub_sopt, Y, SOPTsub, id_s, theta_wht_sopt)
  time_mMAS_xy_wht_est_sopt = proc.time()-tmp

  time_mMAS_xy_sopt = time_wht_sopt + time_mMAS_xy_wht_est_sopt

  tmp = proc.time()
  theta_rMAS_opth_wht_uni = getGMM_rMAS_opth_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, id_uni, theta_wht_uni)
  time_rMAS_opth_wht_est_uni = proc.time()-tmp

  time_rMAS_opth_uni = time_wht_uni + time_rMAS_opth_wht_est_uni

  tmp = proc.time()
  theta_rMAS_opth_wht_sopt = theta0#getGMM_rMAS_opth_wht_Logit(Xsub_sopt, X, Ysub_sopt, Y, SOPTsub, id_s, theta_wht_sopt)
  time_rMAS_opth_wht_est_sopt = proc.time()-tmp

  time_rMAS_opth_sopt = time_wht_sopt + time_rMAS_opth_wht_est_sopt

  tmp = proc.time()
  theta_rMAS_xy_wht_uni = getGMM_rMAS_xy_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, id_uni, theta_wht_uni)
  time_rMAS_xy_wht_est_uni = proc.time()-tmp

  time_rMAS_xy_uni = time_wht_uni + time_rMAS_xy_wht_est_uni

  tmp = proc.time()
  theta_rMAS_xy_wht_sopt = theta0#getGMM_rMAS_xy_wht_Logit(Xsub_sopt, X, Ysub_sopt, Y, SOPTsub, id_s, theta_wht_sopt)
  time_rMAS_xy_wht_est_sopt = proc.time()-tmp

  time_rMAS_xy_sopt = time_wht_sopt + time_rMAS_xy_wht_est_sopt


  tmp = proc.time()
  # w <- rep(1/N,N)
  # coreset <- coreset_exact_qr(M=-(2*Y-1)*X, w = w, m = n)
  # id_cs = coreset$idx
  # Xsub_cs = X[id_cs,]
  # Ysub_cs = Y[id_cs]
  # cssub = coreset$p_out
  theta_cs = theta0#getMLE_wht_Logit(Xsub_cs, Ysub_cs, cssub, start_theta)
  time_cs = proc.time()-tmp

  res = list(whole = theta_whole,
             twhole = time_whole[[3]],
             uni = theta_wht_uni,
             tuni = time_wht_uni[[3]],
             sopt = theta_wht_sopt,
             tsopt = time_wht_sopt[[3]],
             mMAS_opth_uni = theta_mMAS_opth_wht_uni,
             tmMAS_opth_uni = time_mMAS_opth_uni[[3]],
             mMAS_xy_uni = theta_mMAS_xy_wht_uni,
             tmMAS_xy_uni = time_mMAS_xy_uni[[3]],
             mMAS_opth_sopt = theta_mMAS_opth_wht_sopt,
             tmMAS_opth_sopt = time_mMAS_opth_sopt[[3]],
             mMAS_xy_sopt = theta_mMAS_xy_wht_sopt,
             tmMAS_xy_sopt = time_mMAS_xy_sopt[[3]],
             rMAS_opth_uni = theta_rMAS_opth_wht_uni,
             trMAS_opth_uni = time_rMAS_opth_uni[[3]],
             rMAS_xy_uni = theta_rMAS_xy_wht_uni,
             trMAS_xy_uni = time_rMAS_xy_uni[[3]],
             rMAS_opth_sopt = theta_rMAS_opth_wht_sopt,
             trMAS_opth_sopt = time_rMAS_opth_sopt[[3]],
             rMAS_xy_sopt = theta_rMAS_xy_wht_sopt,
             trMAS_xy_sopt = time_rMAS_xy_sopt[[3]],
             cs = theta_cs,
             tcs = time_cs[[3]])

  return(res)
}

N = 1000000
nseq = c(1)*1000
n0 = 1000
dx = 31
rho = 0
simulation = 50

theta0 = c(0,rep(0.2,dx-1))

dim_theta = length(theta0)
Res_whole = array(NA, c(length(nseq), simulation, dim_theta))
Res_uni = array(NA, c(length(nseq), simulation, dim_theta))
Res_mMAS_opth_uni = array(NA, c(length(nseq), simulation, dim_theta))
Res_mMAS_xy_uni = array(NA, c(length(nseq), simulation, dim_theta))
Res_mMAS_opth_sopt = array(NA, c(length(nseq), simulation, dim_theta))
Res_mMAS_xy_sopt = array(NA, c(length(nseq), simulation, dim_theta))
Res_rMAS_opth_uni = array(NA, c(length(nseq), simulation, dim_theta))
Res_rMAS_xy_uni = array(NA, c(length(nseq), simulation, dim_theta))
Res_rMAS_opth_sopt = array(NA, c(length(nseq), simulation, dim_theta))
Res_rMAS_xy_sopt = array(NA, c(length(nseq), simulation, dim_theta))
Res_sopt = array(NA, c(length(nseq), simulation, dim_theta))
Res_ds = array(NA, c(length(nseq), simulation, dim_theta))
Res_cs = array(NA, c(length(nseq), simulation, dim_theta))


Res_twhole = matrix(NA,length(nseq),simulation)
Res_tuni = matrix(NA,length(nseq),simulation)
Res_tmMAS_opth_uni = matrix(NA,length(nseq),simulation)
Res_tmMAS_xy_uni = matrix(NA,length(nseq),simulation)
Res_tmMAS_opth_sopt = matrix(NA,length(nseq),simulation)
Res_tmMAS_xy_sopt = matrix(NA,length(nseq),simulation)
Res_trMAS_opth_uni = matrix(NA,length(nseq),simulation)
Res_trMAS_xy_uni = matrix(NA,length(nseq),simulation)
Res_trMAS_opth_sopt = matrix(NA,length(nseq),simulation)
Res_trMAS_xy_sopt = matrix(NA,length(nseq),simulation)
Res_tsopt = matrix(NA,length(nseq),simulation)
Res_tds = matrix(NA,length(nseq),simulation)
Res_tcs = matrix(NA,length(nseq),simulation)

whole_bias = matrix(NA,length(nseq),length(theta0))
whole_sd = matrix(NA,length(nseq),length(theta0))

uni_bias = matrix(NA,length(nseq),length(theta0))
uni_sd = matrix(NA,length(nseq),length(theta0))

sopt_bias = matrix(NA,length(nseq),length(theta0))
sopt_sd = matrix(NA,length(nseq),length(theta0))

mMAS_opth_uni_bias = matrix(NA,length(nseq),length(theta0))
mMAS_opth_uni_sd = matrix(NA,length(nseq),length(theta0))
mMAS_xy_uni_bias = matrix(NA,length(nseq),length(theta0))
mMAS_xy_uni_sd = matrix(NA,length(nseq),length(theta0))
mMAS_opth_sopt_bias = matrix(NA,length(nseq),length(theta0))
mMAS_opth_sopt_sd = matrix(NA,length(nseq),length(theta0))
mMAS_xy_sopt_bias = matrix(NA,length(nseq),length(theta0))
mMAS_xy_sopt_sd = matrix(NA,length(nseq),length(theta0))

rMAS_opth_uni_bias = matrix(NA,length(nseq),length(theta0))
rMAS_opth_uni_sd = matrix(NA,length(nseq),length(theta0))
rMAS_xy_uni_bias = matrix(NA,length(nseq),length(theta0))
rMAS_xy_uni_sd = matrix(NA,length(nseq),length(theta0))
rMAS_opth_sopt_bias = matrix(NA,length(nseq),length(theta0))
rMAS_opth_sopt_sd = matrix(NA,length(nseq),length(theta0))
rMAS_xy_sopt_bias = matrix(NA,length(nseq),length(theta0))
rMAS_xy_sopt_sd = matrix(NA,length(nseq),length(theta0))

ds_bias = matrix(NA,length(nseq),length(theta0))
ds_sd = matrix(NA,length(nseq),length(theta0))

cs_bias = matrix(NA,length(nseq),length(theta0))
cs_sd = matrix(NA,length(nseq),length(theta0))


twhole = rep(NA,length(nseq))
tuni = rep(NA,length(nseq))
tmMAS_opth_uni = rep(NA,length(nseq))
tmMAS_xy_uni = rep(NA,length(nseq))
tmMAS_opth_sopt = rep(NA,length(nseq))
tmMAS_xy_sopt = rep(NA,length(nseq))
trMAS_opth_uni = rep(NA,length(nseq))
trMAS_xy_uni = rep(NA,length(nseq))
trMAS_opth_sopt = rep(NA,length(nseq))
trMAS_xy_sopt = rep(NA,length(nseq))
tsopt = rep(NA,length(nseq))
tds = rep(NA,length(nseq))
tcs = rep(NA,length(nseq))

for(k in  1:length(nseq)){
  n = nseq[k]

  cl <- parallel::makeCluster(50, setup_strategy = "sequential")
  parallel::clusterExport(cl, c("N", "n", "dx", "rho", "theta0", "n0","k"))
  parallel::clusterEvalQ(cl, {
    library(fastGHQuad)
    source("functions.R")
  })
  Res <- parallel::parLapply(cl, 1:simulation, my_fun)
  parallel::stopCluster(cl)

  for (i in 1:simulation) {
    res_sketch = sketch_fun(i)
    Res_ds[k,i,] = res_sketch$ds
    Res_tds[k,i] = res_sketch$tds

    Res_whole[k,i,] = Res[[i]]$whole
    Res_uni[k,i,] = Res[[i]]$uni
    Res_mMAS_opth_uni[k,i,] = Res[[i]]$mMAS_opth_uni
    Res_mMAS_xy_uni[k,i,] = Res[[i]]$mMAS_xy_uni
    Res_mMAS_opth_sopt[k,i,] = Res[[i]]$mMAS_opth_sopt
    Res_mMAS_xy_sopt[k,i,] = Res[[i]]$mMAS_xy_sopt
    Res_rMAS_opth_uni[k,i,] = Res[[i]]$rMAS_opth_uni
    Res_rMAS_xy_uni[k,i,] = Res[[i]]$rMAS_xy_uni
    Res_rMAS_opth_sopt[k,i,] = Res[[i]]$rMAS_opth_sopt
    Res_rMAS_xy_sopt[k,i,] = Res[[i]]$rMAS_xy_sopt
    Res_sopt[k,i,] = Res[[i]]$sopt
    Res_cs[k,i,] = Res[[i]]$cs

    Res_twhole[k,i] = Res[[i]]$twhole
    Res_tuni[k,i] = Res[[i]]$tuni
    Res_tmMAS_opth_uni[k,i] = Res[[i]]$tmMAS_opth_uni
    Res_tmMAS_xy_uni[k,i] = Res[[i]]$tmMAS_xy_uni
    Res_tmMAS_opth_sopt[k,i] = Res[[i]]$tmMAS_opth_sopt
    Res_tmMAS_xy_sopt[k,i] = Res[[i]]$tmMAS_xy_sopt
    Res_trMAS_opth_uni[k,i] = Res[[i]]$trMAS_opth_uni
    Res_trMAS_xy_uni[k,i] = Res[[i]]$trMAS_xy_uni
    Res_trMAS_opth_sopt[k,i] = Res[[i]]$trMAS_opth_sopt
    Res_trMAS_xy_sopt[k,i] = Res[[i]]$trMAS_xy_sopt
    Res_tsopt[k,i] = Res[[i]]$tsopt
    Res_tcs[k,i] = Res[[i]]$tcs
  }

  whole_bias[k,] = colMeans(Res_whole[k,,])-theta0
  whole_sd[k,] = sqrt(colMeans((Res_whole[k,,]-rep(1,simulation)%*%t(colMeans(Res_whole[k,,])))^2))

  uni_bias[k,] = colMeans(Res_uni[k,,])-theta0
  uni_sd[k,] = sqrt(colMeans((Res_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_uni[k,,])))^2))

  sopt_bias[k,] = colMeans(Res_sopt[k,,])-theta0
  sopt_sd[k,] = sqrt(colMeans((Res_sopt[k,,]-rep(1,simulation)%*%t(colMeans(Res_sopt[k,,])))^2))

  mMAS_opth_uni_bias[k,] = colMeans(Res_mMAS_opth_uni[k,,])-theta0
  mMAS_opth_uni_sd[k,] = sqrt(colMeans((Res_mMAS_opth_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_mMAS_opth_uni[k,,])))^2))
  mMAS_xy_uni_bias[k,] = colMeans(Res_mMAS_xy_uni[k,,])-theta0
  mMAS_xy_uni_sd[k,] = sqrt(colMeans((Res_mMAS_xy_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_mMAS_xy_uni[k,,])))^2))
  mMAS_opth_sopt_bias[k,] = colMeans(Res_mMAS_opth_sopt[k,,])-theta0
  mMAS_opth_sopt_sd[k,] = sqrt(colMeans((Res_mMAS_opth_sopt[k,,]-rep(1,simulation)%*%t(colMeans(Res_mMAS_opth_sopt[k,,])))^2))
  mMAS_xy_sopt_bias[k,] = colMeans(Res_mMAS_xy_sopt[k,,])-theta0
  mMAS_xy_sopt_sd[k,] = sqrt(colMeans((Res_mMAS_xy_sopt[k,,]-rep(1,simulation)%*%t(colMeans(Res_mMAS_xy_sopt[k,,])))^2))

  rMAS_opth_uni_bias[k,] = colMeans(Res_rMAS_opth_uni[k,,])-theta0
  rMAS_opth_uni_sd[k,] = sqrt(colMeans((Res_rMAS_opth_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_rMAS_opth_uni[k,,])))^2))
  rMAS_xy_uni_bias[k,] = colMeans(Res_rMAS_xy_uni[k,,])-theta0
  rMAS_xy_uni_sd[k,] = sqrt(colMeans((Res_rMAS_xy_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_rMAS_xy_uni[k,,])))^2))
  rMAS_opth_sopt_bias[k,] = colMeans(Res_rMAS_opth_sopt[k,,])-theta0
  rMAS_opth_sopt_sd[k,] = sqrt(colMeans((Res_rMAS_opth_sopt[k,,]-rep(1,simulation)%*%t(colMeans(Res_rMAS_opth_sopt[k,,])))^2))
  rMAS_xy_sopt_bias[k,] = colMeans(Res_rMAS_xy_sopt[k,,])-theta0
  rMAS_xy_sopt_sd[k,] = sqrt(colMeans((Res_rMAS_xy_sopt[k,,]-rep(1,simulation)%*%t(colMeans(Res_rMAS_xy_sopt[k,,])))^2))

  ds_bias[k,] = colMeans(Res_ds[k,,])-theta0
  ds_sd[k,] = sqrt(colMeans((Res_ds[k,,]-rep(1,simulation)%*%t(colMeans(Res_ds[k,,])))^2))

  cs_bias[k,] = colMeans(Res_cs[k,,])-theta0
  cs_sd[k,] = sqrt(colMeans((Res_cs[k,,]-rep(1,simulation)%*%t(colMeans(Res_cs[k,,])))^2))


  twhole[k] = mean(Res_twhole[k,])
  tuni[k] = mean(Res_tuni[k,])
  tmMAS_opth_uni[k] = mean(Res_tmMAS_opth_uni[k,])
  tmMAS_xy_uni[k] = mean(Res_tmMAS_xy_uni[k,])
  tmMAS_opth_sopt[k] = mean(Res_tmMAS_opth_sopt[k,])
  tmMAS_xy_sopt[k] = mean(Res_tmMAS_xy_sopt[k,])
  trMAS_opth_uni[k] = mean(Res_trMAS_opth_uni[k,])
  trMAS_xy_uni[k] = mean(Res_trMAS_xy_uni[k,])
  trMAS_opth_sopt[k] = mean(Res_trMAS_opth_sopt[k,])
  trMAS_xy_sopt[k] = mean(Res_trMAS_xy_sopt[k,])
  tsopt[k] = mean(Res_tsopt[k,])
  tds[k] = mean(Res_tds[k,])
  tcs[k] = mean(Res_tcs[k,])


  print("Bias of each dimension")
  res_bias = data.frame(whole = round(whole_bias[k,],3),
                        uni=round(uni_bias[k,],3),
                        sopt=round(sopt_bias[k,],3),
                        ds=round(ds_bias[k,],3),
                        cs=round(cs_bias[k,],3),
                        mMAS_xy_uni=round(mMAS_xy_uni_bias[k,],3),
                        mMAS_xy_sopt=round(mMAS_xy_sopt_bias[k,],3),
                        mMAS_opth_uni=round(mMAS_opth_uni_bias[k,],3),
                        mMAS_opth_sopt=round(mMAS_opth_sopt_bias[k,],3),
                        rMAS_xy_uni=round(rMAS_xy_uni_bias[k,],3),
                        rMAS_xy_sopt=round(rMAS_xy_sopt_bias[k,],3),
                        rMAS_opth_uni=round(rMAS_opth_uni_bias[k,],3),
                        rMAS_opth_sopt=round(rMAS_opth_sopt_bias[k,],3))
  print(res_bias)

  print("SD of each dimension")
  res_sd = data.frame(whole = round(whole_sd[k,],3),
                      uni=round(uni_sd[k,],3),
                      sopt=round(sopt_sd[k,],3),
                      ds=round(ds_sd[k,],3),
                      cs=round(cs_sd[k,],3),
                      mMAS_xy_uni=round(mMAS_xy_uni_sd[k,],3),
                      mMAS_xy_sopt=round(mMAS_xy_sopt_sd[k,],3),
                      mMAS_opth_uni=round(mMAS_opth_uni_sd[k,],3),
                      mMAS_opth_sopt=round(mMAS_opth_sopt_sd[k,],3),
                      rMAS_xy_uni=round(rMAS_xy_uni_sd[k,],3),
                      rMAS_xy_sopt=round(rMAS_xy_sopt_sd[k,],3),
                      rMAS_opth_uni=round(rMAS_opth_uni_sd[k,],3),
                      rMAS_opth_sopt=round(rMAS_opth_sopt_sd[k,],3))
  print(res_sd)



  print("Computing Time")
  res_time = data.frame(twhole = round(twhole[k],3),
                        tuni=round(tuni[k],3),
                        tsopt=round(tsopt[k],3),
                        tds=round(tds[k],3),
                        tcs=round(tcs[k],3),
                        tmMAS_xy_uni=round(tmMAS_xy_uni[k],3),
                        tmMAS_xy_sopt=round(tmMAS_xy_sopt[k],3),
                        tmMAS_opth_uni=round(tmMAS_opth_uni[k],3),
                        tmMAS_opth_sopt=round(tmMAS_opth_sopt[k],3),
                        trMAS_xy_uni=round(trMAS_xy_uni[k],3),
                        trMAS_xy_sopt=round(trMAS_xy_sopt[k],3),
                        trMAS_opth_uni=round(trMAS_opth_uni[k],3),
                        trMAS_opth_sopt=round(trMAS_opth_sopt[k],3))
  print(res_time)
}


time_ignore = proc.time()-tmp

print(time_ignore)

#save.image(file = "mMAS.RData")

