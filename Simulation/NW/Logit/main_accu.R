rm(list = ls())
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
tmp = proc.time()
source("functions.R")
library(DIRECT)
library(fastGHQuad)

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


  ############## Sampling Probability: UNI ################
  tmp = proc.time()

  uni = rep(n/N,N)
  I <- rbinom(1:N, 1, uni)
  id_uni = as.logical(I)
  Xsub_uni <- X[id_uni,]
  Ysub_uni <- Y[id_uni]
  UNIsub = uni[id_uni]
  time_sample_uni = proc.time()-tmp

  ##############################################################
  tmp = proc.time()
  theta_wht_uni = getMLE_wht_Logit(Xsub_uni, Ysub_uni, UNIsub, start_theta)
  time_wht_est_uni = proc.time()-tmp

  time_wht_uni = time_sample_uni + time_wht_est_uni

  tmp = proc.time()
  theta_mMAS_opth_wht_uni = getGMM_mMAS_opth_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, id_uni, theta_wht_uni)
  time_mMAS_opth_wht_est_uni = proc.time()-tmp

  time_mMAS_opth_uni = time_wht_uni + time_mMAS_opth_wht_est_uni

  tmp = proc.time()
  theta_rMAS_opth_wht_uni = getGMM_rMAS_opth_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, id_uni, theta_wht_uni)
  time_rMAS_opth_wht_est_uni = proc.time()-tmp

  time_rMAS_opth_uni = time_wht_uni + time_rMAS_opth_wht_est_uni


  tmp = proc.time()
  G = - as.matrix(t(as.vector(exp(X%*%theta_wht_uni)/((1+exp(X%*%theta_wht_uni))^2))*X)%*%X, dx, dx)/N
  J = colMeans(as.vector(Y-exp(X%*%theta_wht_uni)/(1+exp(X%*%theta_wht_uni)))*X)
  theta_NW = theta_wht_uni - ginv(G)%*%J
  time_NW = time_wht_uni + proc.time()-tmp


  res = list(uni = theta_wht_uni,
             mMAS_opth_uni = theta_mMAS_opth_wht_uni,
             rMAS_opth_uni = theta_rMAS_opth_wht_uni,
             NW = theta_NW)

  return(res)
}


N = 10000000
nseq = c(100,1000,2000)
n0 = 100
dx = 10 # include intercept term
rho = 0
simulation = 1000

theta0 = c(0,0.25,0.5,0.75,rep(1,dx-4))

dim_theta = length(theta0)
Res_uni = array(NA, c(length(nseq), simulation, dim_theta))
Res_mMAS_opth_uni = array(NA, c(length(nseq), simulation, dim_theta))
Res_rMAS_opth_uni = array(NA, c(length(nseq), simulation, dim_theta))
Res_NW = array(NA, c(length(nseq), simulation, dim_theta))

uni_bias = matrix(NA,length(nseq),dim_theta)
uni_sd = matrix(NA,length(nseq),dim_theta)
mMAS_opth_uni_bias = matrix(NA,length(nseq),dim_theta)
mMAS_opth_uni_sd = matrix(NA,length(nseq),dim_theta)
rMAS_opth_uni_bias = matrix(NA,length(nseq),dim_theta)
rMAS_opth_uni_sd = matrix(NA,length(nseq),dim_theta)
NW_bias = matrix(NA,length(nseq),dim_theta)
NW_sd = matrix(NA,length(nseq),dim_theta)


for(k in 1:length(nseq)){

  n = nseq[k]

  cl <<- parallel::makeCluster(40, setup_strategy = "sequential")
  parallel::clusterExport(cl, c("N","n","dx", "rho", "theta0","n0"))
  parallel::clusterEvalQ(cl,c(source("functions.R"),library("fastGHQuad")))
  Res = parallel::parLapply(cl, 1:simulation, my_fun)
  parallel::stopCluster(cl)

  for (i in 1:simulation) {

    Res_uni[k,i,] = Res[[i]]$uni
    Res_mMAS_opth_uni[k,i,] = Res[[i]]$mMAS_opth_uni
    Res_rMAS_opth_uni[k,i,] = Res[[i]]$rMAS_opth_uni
    Res_NW[k,i,] = Res[[i]]$NW

  }


  uni_bias[k,] = colMeans(Res_uni[k,,])-theta0
  uni_sd[k,] = sqrt(colMeans((Res_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_uni[k,,])))^2))

  mMAS_opth_uni_bias[k,] = colMeans(Res_mMAS_opth_uni[k,,])-theta0
  mMAS_opth_uni_sd[k,] = sqrt(colMeans((Res_mMAS_opth_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_mMAS_opth_uni[k,,])))^2))

  rMAS_opth_uni_bias[k,] = colMeans(Res_rMAS_opth_uni[k,,])-theta0
  rMAS_opth_uni_sd[k,] = sqrt(colMeans((Res_rMAS_opth_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_rMAS_opth_uni[k,,])))^2))

  NW_bias[k,] = colMeans(Res_NW[k,,])-theta0
  NW_sd[k,] = sqrt(colMeans((Res_NW[k,,]-rep(1,simulation)%*%t(colMeans(Res_NW[k,,])))^2))


  print("Bias of each dimension")
  res_bias = data.frame(uni=round(uni_bias[k,],3),
                        NW=round(NW_bias[k,],3),
                        mMAS_opth_uni=round(rMAS_opth_uni_bias[k,],3),
                        rMAS_opth_uni=round(rMAS_opth_uni_bias[k,],3))
  print(res_bias)

  print("SD of each dimension")
  res_sd = data.frame(uni=round(uni_sd[k,],3),
                      NW=round(NW_sd[k,],3),
                      mMAS_opth_uni=round(mMAS_opth_uni_sd[k,],3),
                      rMAS_opth_uni=round(rMAS_opth_uni_sd[k,],3))
  print(res_sd)

}

time_ignore = proc.time()-tmp

print(time_ignore)

#save.image(file = "mMAS.RData")

