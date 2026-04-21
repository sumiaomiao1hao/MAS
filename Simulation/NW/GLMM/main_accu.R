rm(list = ls())
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
tmp = proc.time()
source("functions.R")
library(DIRECT)
library(fastGHQuad)

my_fun <- function(sim) {
  set.seed(sim)

  U = rnorm(N,0,1)
  ni = 3
  Y = matrix(NA,N,ni)
  X = array(NA, c(N, dx, ni))
  for(j in 1:ni){
    Xi = matrix(NA,N,dx-1)
    for(i in 1:(dx-1)){
      Xi[,i] = runif(N, -1, 1)
    }
    A = matrix(rep(c(1,rho, rep(0, dx-2)), dx)[1:(dx-1)^2], dx-1)
    X[,1,j] = rep(1,N)
    X[,2:dx,j] = Xi%*%A
    fmodel = exp(X[,,j]%*%theta0+U)/(1+exp(X[,,j]%*%theta0+U))
    Y[,j] = as.numeric(fmodel>runif(N,0,1))
  }

  start_theta = rep(1.5,dx+1) # Not zero initial values

  ###### Pilot sample ############
  tmp = proc.time()

  uni_0 = rep(n0/N,N)
  I_0 <- rbinom(1:N, 1, uni_0)
  id_0 = as.logical(I_0)
  Xsub_0 <- X[id_0,,]
  Ysub_0 <- Y[id_0,]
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
  Xsub_uni <- X[id_uni,,]
  Ysub_uni <- Y[id_uni,]
  UNIsub = uni[id_uni]
  time_sample_uni = proc.time()-tmp

  ################## OPT Approximated h ##############

  tmp = proc.time()
  para1 = theta_init[-1]
  para2 = theta_init[1]
  rule10  <- gaussHermiteData(10)

  val1_nume = c()
  val1_deno = c()
  for(i in 1:sum(id_0)){
    x = Xsub_0[i,,]
    y = Ysub_0[i,]
    f1 <- function(u){
      z1 = 0
      for(j in 1:ni){
        z1 = z1 + (sqrt(2)*para2*y[j]*u-log(1+exp(as.vector(para1%*%x[,j])+sqrt(2)*para2*u)))
      }
      return((exp(z1))/(sqrt(pi)))
    }
    f2 <- function(u){
      z1 = 0
      z2 = 0
      for(j in 1:ni){
        z1 = z1 + (sqrt(2)*para2*y[j]*u-log(1+exp(as.vector(para1%*%x[,j])+sqrt(2)*para2*u)))
        z2 = z2 + (sqrt(2)*y[j]*u-sqrt(2)*u*exp(as.vector(para1%*%x[,j])+sqrt(2)*para2*u)/(1+exp(as.vector(para1%*%x[,j])+sqrt(2)*para2*u)))
      }
      return((exp(z1)*z2)/(sqrt(pi)))
    }
    val1_nume[i] = ghQuad(f2,rule10)
    val1_deno[i] = ghQuad(f1,rule10)
  }
  val1 = val1_nume/val1_deno

  val2_part1 = matrix(0,sum(id_0),dx)
  for (j in 1:ni) {
    val2_part1 = val2_part1 + Ysub_0[,j]*Xsub_0[,,j]
  }
  val2_part2 = matrix(NA,sum(id_0),dx)
  for (i in 1:sum(id_0)) {
    x = Xsub_0[i,,]
    y = Ysub_0[i,]
    for (d in 1:dx) {
      f3 <- function(u){
        z1 = 0
        z3 = 0
        for(j in 1:ni){
          z1 = z1 + (sqrt(2)*para2*y[j]*u-log(1+exp(as.vector(para1%*%x[,j])+sqrt(2)*para2*u)))
          z3 = z3 + x[d,j]*exp(as.vector(para1%*%x[,j])+sqrt(2)*para2*u)/(1+exp(as.vector(para1%*%x[,j])+sqrt(2)*para2*u))
        }
        return((exp(z1)*z3)/(sqrt(pi)))
      }
      val2_part2[i,d] = ghQuad(f3,rule10)
    }
  }
  val2 = val2_part1 - val2_part2/val1_deno

  psi_0 = cbind(val1, val2)
  time_psi_0 = proc.time() - tmp

  apph_fun <- function(xi){
    para1 = xi[-1]
    para2 = xi[1]
    nt0 = dim(Ysub_0)[1]
    ni = dim(Ysub_0)[2]
    hxy = matrix(0,nt0,dx+1)
    hxy1 = matrix(0,nt0,1)
    hxy2 = matrix(0,nt0,dx)
    l0_part = rep(0,nt0)
    l2_part1 = rep(0,nt0)
    l2_part2 = rep(0,nt0)
    for (j in 1:ni) {
      ya = Ysub_0[,j]
      xa = Xsub_0[,,j]
      l0_part  = l0_part + log(2)
      l2_part1  = l2_part1 + (ya-1/2)
      l2_part2  = l2_part2 + 1/4
      hxy2 = hxy2 + as.vector(ya-exp(xa%*%para1)/(1+exp(xa%*%para1)))*xa
    }
    l0 = exp(-l0_part)
    l2 = l0*(l2_part1^2 - l2_part2)
    hxy1 = l2*para2/(l0+l2*para2^2/2)
    hxy = cbind(hxy1,hxy2)

    B = MASS::ginv(t(hxy)%*%hxy)%*%(t(hxy)%*%psi_0)

    val = mean(rowSums((psi_0 - hxy%*%B)^2))

    return(val)
  }
  tmp = proc.time()
  xi = nlminb(start_theta,apph_fun,lower = c(0,rep(-Inf,dx)))$par

  para1 = xi[-1]
  para2 = xi[1]
  nt0 = dim(Ysub_0)[1]
  ni = dim(Ysub_0)[2]
  hxy = matrix(0,nt0,dx+1)
  hxy1 = matrix(0,nt0,1)
  hxy2 = matrix(0,nt0,dx)
  l0_part = rep(0,nt0)
  l2_part1 = rep(0,nt0)
  l2_part2 = rep(0,nt0)
  for (j in 1:ni) {
    ya = Ysub_0[,j]
    xa = Xsub_0[,,j]
    l0_part  = l0_part + log(2)
    l2_part1  = l2_part1 + (ya-1/2)
    l2_part2  = l2_part2 + 1/4
    hxy2 = hxy2 + as.vector(ya-exp(xa%*%para1)/(1+exp(xa%*%para1)))*xa
  }
  l0 = exp(-l0_part)
  l2 = l0*(l2_part1^2 - l2_part2)
  hxy1 = l2*para2/(l0+l2*para2^2/2)
  hxy = cbind(hxy1,hxy2)

  B = MASS::ginv(t(hxy)%*%hxy)%*%(t(hxy)%*%psi_0)
  time_B = proc.time() - tmp

  ##############################################################
  tmp = proc.time()
  theta_wht_uni = getMLE_wht_Logit(Xsub_uni, Ysub_uni, UNIsub, start_theta)
  time_wht_est_uni = proc.time()-tmp

  time_wht_uni = time_sample_uni  + time_wht_est_uni

  tmp = proc.time()
  theta_mMAS_apph_wht_uni = getGMM_mMAS_apph_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, id_uni, xi, theta_wht_uni)
  time_mMAS_apph_wht_est_uni = proc.time()-tmp

  time_mMAS_apph_uni = time_wht_uni + time_mMAS_apph_wht_est_uni + time_B

  tmp = proc.time()
  theta_rMAS_apph_wht_uni = getGMM_rMAS_apph_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, id_uni, xi, theta_wht_uni)
  time_rMAS_apph_wht_est_uni = proc.time()-tmp

  time_rMAS_apph_uni = time_wht_uni + time_rMAS_apph_wht_est_uni + time_B



  tmp = proc.time()

  xall = X
  yall = Y
  para1_plt = xi[-1]
  para2_plt = xi[1]
  hxy = matrix(0,N,dx+1)
  hxy1 = matrix(0,N,1)
  hxy2 = matrix(0,N,dx)
  l0_part = rep(0,N)
  l2_part1 = rep(0,N)
  l2_part2 = rep(0,N)
  for (j in 1:ni) {
    ya = yall[,j]
    xa = xall[,,j]
    l0_part  = l0_part + log(2)
    l2_part1  = l2_part1 + (ya-1/2)
    l2_part2  = l2_part2 + 1/4
    hxy2 = hxy2 + as.vector(ya-exp(xa%*%para1_plt)/(1+exp(xa%*%para1_plt)))*xa
  }
  l0 = exp(-l0_part)
  l2 = l0*(l2_part1^2 - l2_part2)
  hxy1 = l2*para2_plt/(l0+l2*para2_plt^2/2)
  hxy = cbind(hxy1,hxy2)

  J = colSums((1/N)*hxy)

  para1 = theta_wht_uni[-1]
  para2 = theta_wht_uni[1]
  rule10  <- gaussHermiteData(10)

  val1_nume = c()
  val1_deno = c()
  for(i in 1:sum(id_uni)){
    x = Xsub_uni[i,,]
    y = Ysub_uni[i,]
    f1 <- function(u){
      z1 = 0
      for(j in 1:ni){
        z1 = z1 + (sqrt(2)*para2*y[j]*u-log(1+exp(as.vector(para1%*%x[,j])+sqrt(2)*para2*u)))
      }
      return((exp(z1))/(sqrt(pi)))
    }
    f2 <- function(u){
      z1 = 0
      z2 = 0
      for(j in 1:ni){
        z1 = z1 + (sqrt(2)*para2*y[j]*u-log(1+exp(as.vector(para1%*%x[,j])+sqrt(2)*para2*u)))
        z2 = z2 + (sqrt(2)*y[j]*u-sqrt(2)*u*exp(as.vector(para1%*%x[,j])+sqrt(2)*para2*u)/(1+exp(as.vector(para1%*%x[,j])+sqrt(2)*para2*u)))
      }
      return((exp(z1)*z2)/(sqrt(pi)))
    }
    val1_nume[i] = ghQuad(f2,rule10)
    val1_deno[i] = ghQuad(f1,rule10)
  }
  val1 = val1_nume/val1_deno

  val2_part1 = matrix(0,sum(id_uni),dx)
  for (j in 1:ni) {
    val2_part1 = val2_part1 + Ysub_uni[,j]*Xsub_uni[,,j]
  }
  val2_part2 = matrix(NA,sum(id_uni),dx)
  for (i in 1:sum(id_uni)) {
    x = Xsub_uni[i,,]
    y = Ysub_uni[i,]
    for (d in 1:dx) {
      f3 <- function(u){
        z1 = 0
        z3 = 0
        for(j in 1:ni){
          z1 = z1 + (sqrt(2)*para2*y[j]*u-log(1+exp(as.vector(para1%*%x[,j])+sqrt(2)*para2*u)))
          z3 = z3 + x[d,j]*exp(as.vector(para1%*%x[,j])+sqrt(2)*para2*u)/(1+exp(as.vector(para1%*%x[,j])+sqrt(2)*para2*u))
        }
        return((exp(z1)*z3)/(sqrt(pi)))
      }
      val2_part2[i,d] = ghQuad(f3,rule10)
    }
  }
  val2 = val2_part1 - val2_part2/val1_deno

  psi_uni = cbind(val1, val2)

  G = -t(psi_uni)%*%psi_uni/n

  theta_NW_F = theta_wht_uni - ginv(G)%*%J
  time_NW_F = time_wht_est_uni + proc.time()-tmp + time_B

  res = list(uni = theta_wht_uni,
             mMAS_apph_uni = theta_mMAS_apph_wht_uni,
             rMAS_apph_uni = theta_rMAS_apph_wht_uni,
             NW_F =  theta_NW_F)

  return(res)
}


N = 2*100000
nseq = c(100,1000,2000)
n0 = 100
dx = 10 # include intercept term
rho = 0
simulation = 200

theta0 = c(0,0.2,0.2,0.2,rep(0.2,dx-4))

dim_theta = length(theta0)+1
Res_uni = array(NA, c(length(nseq), simulation, dim_theta))
Res_mMAS_apph_uni = array(NA, c(length(nseq), simulation, dim_theta))
Res_rMAS_apph_uni = array(NA, c(length(nseq), simulation, dim_theta))
Res_NW_F = array(NA, c(length(nseq), simulation, dim_theta))

uni_bias = matrix(NA,length(nseq),dim_theta)
uni_sd = matrix(NA,length(nseq),dim_theta)

mMAS_apph_uni_bias = matrix(NA,length(nseq),dim_theta)
mMAS_apph_uni_sd = matrix(NA,length(nseq),dim_theta)
rMAS_apph_uni_bias = matrix(NA,length(nseq),dim_theta)
rMAS_apph_uni_sd = matrix(NA,length(nseq),dim_theta)
NW_F_bias = matrix(NA,length(nseq),dim_theta)
NW_F_sd = matrix(NA,length(nseq),dim_theta)


for(k in 1: length(nseq)){
  n = nseq[k]

  cl <<- parallel::makeCluster(50, setup_strategy = "sequential")
  parallel::clusterExport(cl, c("N","n","dx", "rho", "theta0","n0"))
  parallel::clusterEvalQ(cl,c(source("functions.R"),library("fastGHQuad")))
  Res = parallel::parLapply(cl, 1:simulation, my_fun)
  parallel::stopCluster(cl)

  for (i in 1:simulation) {

    Res_uni[k,i,] = Res[[i]]$uni
    Res_mMAS_apph_uni[k,i,] = Res[[i]]$mMAS_apph_uni
    Res_rMAS_apph_uni[k,i,] = Res[[i]]$rMAS_apph_uni
    Res_NW_F[k,i,] = Res[[i]]$NW_F

  }


  uni_bias[k,] = colMeans(Res_uni[k,,])-c(1,theta0)
  uni_sd[k,] = sqrt(colMeans((Res_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_uni[k,,])))^2))

  mMAS_apph_uni_bias[k,] = colMeans(Res_mMAS_apph_uni[k,,])-c(1,theta0)
  mMAS_apph_uni_sd[k,] = sqrt(colMeans((Res_mMAS_apph_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_mMAS_apph_uni[k,,])))^2))
  rMAS_apph_uni_bias[k,] = colMeans(Res_rMAS_apph_uni[k,,])-c(1,theta0)
  rMAS_apph_uni_sd[k,] = sqrt(colMeans((Res_rMAS_apph_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_rMAS_apph_uni[k,,])))^2))

  NW_F_bias[k,] = colMeans(Res_NW_F[k,,])-c(1,theta0)
  NW_F_sd[k,] = sqrt(colMeans((Res_NW_F[k,,]-rep(1,simulation)%*%t(colMeans(Res_NW_F[k,,])))^2))

  print("Bias of each dimension")
  res_bias = data.frame(uni=round(uni_bias[k,],3),
                        NW_F=round(NW_F_bias[k,],3),
                        mMAS_apph_uni=round(mMAS_apph_uni_bias[k,],3),
                        rMAS_apph_uni=round(rMAS_apph_uni_bias[k,],3))
  print(res_bias)

  print("SD of each dimension")
  res_sd = data.frame(uni=round(uni_sd[k,],3),
                      NW_F=round(NW_F_sd[k,],3),
                      mMAS_apph_uni=round(mMAS_apph_uni_sd[k,],3),
                      rMAS_apph_uni=round(rMAS_apph_uni_sd[k,],3))
  print(res_sd)
}

time_ignore = proc.time()-tmp

print(time_ignore)

#save.image(file = "mMAS.RData")

