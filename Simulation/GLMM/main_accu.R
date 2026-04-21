
rm(list = ls())
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
tmp = proc.time()
source("Functions.R")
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

  ###### Whole #########

  tmp = proc.time()
  theta_whole = c(1,theta0)#getMLE_whole_Logit(X, Y, start_theta)
  time_whole = proc.time()-tmp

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
      l0_part  = l0_part + log(1+exp(xa%*%para1))
      l2_part1  = l2_part1 + (ya-exp(xa%*%para1)/(1+exp(xa%*%para1)))
      l2_part2  = l2_part2 + exp(xa%*%para1)/((1+exp(xa%*%para1))^2)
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
    l0_part  = l0_part + log(1+exp(xa%*%para1))
    l2_part1  = l2_part1 + (ya-exp(xa%*%para1)/(1+exp(xa%*%para1)))
    l2_part2  = l2_part2 + exp(xa%*%para1)/((1+exp(xa%*%para1))^2)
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

  time_mMAS_apph_uni = time_wht_uni + time_mMAS_apph_wht_est_uni

  tmp = proc.time()
  theta_mMAS_xy_wht_uni =getGMM_mMAS_xy_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, id_uni, theta_wht_uni)
  time_mMAS_xy_wht_est_uni = proc.time()-tmp

  time_mMAS_xy_uni = time_wht_uni + time_mMAS_xy_wht_est_uni

  tmp = proc.time()
  theta_rMAS_xy_wht_uni = getGMM_rMAS_xy_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, id_uni, theta_wht_uni)
  time_rMAS_xy_wht_est_uni = proc.time()-tmp

  time_rMAS_xy_uni = time_wht_uni + time_rMAS_xy_wht_est_uni

  tmp = proc.time()
  theta_rMAS_apph_wht_uni = getGMM_rMAS_apph_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, id_uni, xi, theta_wht_uni)
  time_rMAS_apph_wht_est_uni = proc.time()-tmp

  time_rMAS_apph_uni = time_wht_uni + time_rMAS_apph_wht_est_uni + time_B
  # #####################################################################
  #
  tmp = proc.time()
  #
  # para1 = theta_init[-1]
  # para2 = theta_init[1]
  # rule10  <- gaussHermiteData(10)
  #
  # val1_nume = c()
  # val1_deno = c()
  # for(i in 1:N){
  #   x = X[i,,]
  #   y = Y[i,]
  #   f1 <- function(u){
  #     z1 = 0
  #     for(j in 1:ni){
  #       z1 = z1 + (sqrt(2)*para2*y[j]*u-log(1+exp(as.vector(para1%*%x[,j])+sqrt(2)*para2*u)))
  #     }
  #     return((exp(z1))/(sqrt(pi)))
  #   }
  #   f2 <- function(u){
  #     z1 = 0
  #     z2 = 0
  #     for(j in 1:ni){
  #       z1 = z1 + (sqrt(2)*para2*y[j]*u-log(1+exp(as.vector(para1%*%x[,j])+sqrt(2)*para2*u)))
  #       z2 = z2 + (sqrt(2)*y[j]*u-sqrt(2)*u*exp(as.vector(para1%*%x[,j])+sqrt(2)*para2*u)/(1+exp(as.vector(para1%*%x[,j])+sqrt(2)*para2*u)))
  #     }
  #     return((exp(z1)*z2)/(sqrt(pi)))
  #   }
  #   val1_nume[i] = ghQuad(f2,rule10)
  #   val1_deno[i] = ghQuad(f1,rule10)
  # }
  # val1 = val1_nume/val1_deno
  #
  # val2_part1 = matrix(0,N,dx)
  # for (j in 1:ni) {
  #   val2_part1 = val2_part1 + Y[,j]*X[,,j]
  # }
  # val2_part2 = matrix(NA,N,dx)
  # for (i in 1:N) {
  #   x = X[i,,]
  #   y = Y[i,]
  #   for (d in 1:dx) {
  #     f3 <- function(u){
  #       z1 = 0
  #       z3 = 0
  #       for(j in 1:ni){
  #         z1 = z1 + (sqrt(2)*para2*y[j]*u-log(1+exp(as.vector(para1%*%x[,j])+sqrt(2)*para2*u)))
  #         z3 = z3 + x[d,j]*exp(as.vector(para1%*%x[,j])+sqrt(2)*para2*u)/(1+exp(as.vector(para1%*%x[,j])+sqrt(2)*para2*u))
  #       }
  #       return((exp(z1)*z3)/(sqrt(pi)))
  #     }
  #     val2_part2[i,d] = ghQuad(f3,rule10)
  #   }
  # }
  # val2 = val2_part1 - val2_part2/val1_deno
  #
  # psi = cbind(val1, val2)
  time_score = proc.time()-tmp
  #
  tmp = proc.time()
  # psi_0 = psi[id_0,]
  # G_1 = -t(psi_0)%*%psi_0/n0
  # hs_0 = ginv(G_1)%*%t(psi_0)
  #
  # ls_0 = sqrt(colSums(hs_0^2))
  # ls_0[ls_0>100] = 100
  # c_s = uniroot(function(c) mean(as.numeric(ls_0>c)+c^(-1)*ls_0*as.numeric(ls_0<c))-n/N, c(10^(-50),5000000),tol =10^(-30))$root
  #
  # hs = ginv(G_1)%*%t(psi)
  # ls = sqrt(colSums(hs^2))
  # ls[ls>100] = 100
  # sopt = as.numeric(ls>c_s)+c_s^(-1)*ls*as.numeric(ls<=c_s)
  #
  # R_s <- rbinom(1:N, 1, sopt)
  # id_sopt = as.logical(R_s)
  # Xsub_sopt <- X[id_sopt,,]
  # Ysub_sopt <- Y[id_sopt,]
  # SOPTsub = sopt[id_sopt]
  time_sample_sopt = proc.time()-tmp

  ####
  tmp = proc.time()
  theta_wht_sopt = c(1,theta0)#getMLE_wht_Logit(Xsub_sopt, Ysub_sopt, SOPTsub, start_theta)
  time_wht_est_sopt = proc.time()-tmp

  time_wht_sopt = time_score + time_sample_uni0 + time_est_uni0 + time_sample_sopt + time_wht_est_sopt

  tmp = proc.time()
  theta_mMAS_xy_wht_sopt = c(1,theta0)#getGMM_mMAS_xy_wht_Logit(Xsub_sopt, X, Ysub_sopt, Y, SOPTsub, id_sopt, theta_wht_sopt)
  time_mMAS_xy_wht_est_sopt = proc.time()-tmp

  time_mMAS_xy_sopt = time_wht_sopt + time_mMAS_xy_wht_est_sopt

  tmp = proc.time()
  theta_rMAS_xy_wht_sopt = c(1,theta0)#getGMM_rMAS_xy_wht_Logit(Xsub_sopt, X, Ysub_sopt, Y, SOPTsub, id_sopt, theta_wht_sopt)
  time_rMAS_xy_wht_est_sopt = proc.time()-tmp

  time_rMAS_xy_sopt = time_wht_sopt + time_rMAS_xy_wht_est_sopt

  tmp = proc.time()
  theta_mMAS_apph_wht_sopt = c(1,theta0)#getGMM_mMAS_apph_wht_Logit(Xsub_sopt, X, Ysub_sopt, Y, SOPTsub, id_sopt, xi, theta_wht_sopt)
  time_mMAS_apph_wht_est_sopt = proc.time()-tmp

  time_mMAS_apph_sopt = time_wht_sopt + time_mMAS_apph_wht_est_sopt


  tmp = proc.time()
  theta_rMAS_apph_wht_sopt = c(1,theta0)#getGMM_rMAS_apph_wht_Logit(Xsub_sopt, X, Ysub_sopt, Y, SOPTsub, id_sopt, xi, theta_wht_sopt)
  time_rMAS_apph_wht_est_sopt = proc.time()-tmp

  time_rMAS_apph_sopt = time_wht_sopt + time_rMAS_apph_wht_est_sopt + time_B


  res = list(whole = theta_whole,
             twhole = time_whole[[3]],
             uni = theta_wht_uni,
             tuni = time_wht_uni[[3]],
             mMAS_apph_uni = theta_mMAS_apph_wht_uni,
             tmMAS_apph_uni = time_mMAS_apph_uni[[3]],
             mMAS_xy_uni = theta_mMAS_xy_wht_uni,
             tmMAS_xy_uni = time_mMAS_xy_uni[[3]],
             rMAS_xy_uni = theta_rMAS_xy_wht_uni,
             trMAS_xy_uni = time_rMAS_xy_uni[[3]],
             rMAS_apph_uni = theta_rMAS_apph_wht_uni,
             trMAS_apph_uni = time_rMAS_apph_uni[[3]],
             sopt = theta_wht_sopt,
             tsopt = time_wht_sopt[[3]],
             mMAS_xy_sopt = theta_mMAS_xy_wht_sopt,
             tmMAS_xy_sopt = time_mMAS_xy_sopt[[3]],
             mMAS_apph_sopt = theta_mMAS_apph_wht_sopt,
             tmMAS_apph_sopt = time_mMAS_apph_sopt[[3]],
             rMAS_xy_sopt = theta_rMAS_xy_wht_sopt,
             trMAS_xy_sopt = time_rMAS_xy_sopt[[3]],
             rMAS_apph_sopt = theta_rMAS_apph_wht_sopt,
             trMAS_apph_sopt = time_rMAS_apph_sopt[[3]])

  return(res)
}

N = 1000000
nseq = c(1000)#100,1000,10000; whole data based estimator runs only for one n
n0 = 1000
dx = 31 # include intercept term
rho = 0
simulation = 50

theta0 = c(0,rep(0.2,dx-1))

dim_theta = length(theta0)+1
Res_whole = array(NA, c(length(nseq), simulation, dim_theta))
Res_uni = array(NA, c(length(nseq), simulation, dim_theta))
Res_mMAS_apph_uni = array(NA, c(length(nseq), simulation, dim_theta))
Res_mMAS_xy_uni = array(NA, c(length(nseq), simulation, dim_theta))
Res_rMAS_xy_uni = array(NA, c(length(nseq), simulation, dim_theta))

Res_twhole = matrix(NA,length(nseq),simulation)
Res_tuni = matrix(NA,length(nseq),simulation)
Res_tmMAS_apph_uni = matrix(NA,length(nseq),simulation)
Res_tmMAS_xy_uni = matrix(NA,length(nseq),simulation)
Res_trMAS_xy_uni = matrix(NA,length(nseq),simulation)
Res_rMAS_apph_uni = array(NA, c(length(nseq), simulation, dim_theta))
Res_trMAS_apph_uni = matrix(NA,length(nseq),simulation)

Res_sopt = array(NA, c(length(nseq), simulation, dim_theta))
Res_mMAS_apph_sopt = array(NA, c(length(nseq), simulation, dim_theta))
Res_mMAS_xy_sopt = array(NA, c(length(nseq), simulation, dim_theta))
Res_rMAS_xy_sopt = array(NA, c(length(nseq), simulation, dim_theta))

Res_tsopt = matrix(NA,length(nseq),simulation)
Res_tmMAS_apph_sopt = matrix(NA,length(nseq),simulation)
Res_tmMAS_xy_sopt = matrix(NA,length(nseq),simulation)
Res_trMAS_xy_sopt = matrix(NA,length(nseq),simulation)
Res_rMAS_apph_sopt = array(NA, c(length(nseq), simulation, dim_theta))
Res_trMAS_apph_sopt = matrix(NA,length(nseq),simulation)


whole_bias = matrix(NA,length(nseq),dim_theta)
whole_sd = matrix(NA,length(nseq),dim_theta)

uni_bias = matrix(NA,length(nseq),dim_theta)
uni_sd = matrix(NA,length(nseq),dim_theta)

mMAS_apph_uni_bias = matrix(NA,length(nseq),dim_theta)
mMAS_apph_uni_sd = matrix(NA,length(nseq),dim_theta)
mMAS_xy_uni_bias = matrix(NA,length(nseq),dim_theta)
mMAS_xy_uni_sd = matrix(NA,length(nseq),dim_theta)

rMAS_xy_uni_bias = matrix(NA,length(nseq),dim_theta)
rMAS_xy_uni_sd = matrix(NA,length(nseq),dim_theta)
rMAS_apph_uni_bias = matrix(NA,length(nseq),dim_theta)
rMAS_apph_uni_sd = matrix(NA,length(nseq),dim_theta)

twhole = rep(NA,length(nseq))
tuni = rep(NA,length(nseq))
tmMAS_apph_uni = rep(NA,length(nseq))
tmMAS_xy_uni = rep(NA,length(nseq))
trMAS_xy_uni = rep(NA,length(nseq))
trMAS_apph_uni = rep(NA,length(nseq))

sopt_bias = matrix(NA,length(nseq),dim_theta)
sopt_sd = matrix(NA,length(nseq),dim_theta)

mMAS_apph_sopt_bias = matrix(NA,length(nseq),dim_theta)
mMAS_apph_sopt_sd = matrix(NA,length(nseq),dim_theta)
mMAS_xy_sopt_bias = matrix(NA,length(nseq),dim_theta)
mMAS_xy_sopt_sd = matrix(NA,length(nseq),dim_theta)

rMAS_xy_sopt_bias = matrix(NA,length(nseq),dim_theta)
rMAS_xy_sopt_sd = matrix(NA,length(nseq),dim_theta)
rMAS_apph_sopt_bias = matrix(NA,length(nseq),dim_theta)
rMAS_apph_sopt_sd = matrix(NA,length(nseq),dim_theta)

tsopt = rep(NA,length(nseq))
tmMAS_apph_sopt = rep(NA,length(nseq))
tmMAS_xy_sopt = rep(NA,length(nseq))
trMAS_xy_sopt = rep(NA,length(nseq))
trMAS_apph_sopt = rep(NA,length(nseq))

for(k in  1:length(nseq)){
  n = nseq[k]

  cl <<- parallel::makeCluster(50, setup_strategy = "sequential")
  parallel::clusterExport(cl, c("N","n","dx", "rho", "theta0","n0"))
  parallel::clusterEvalQ(cl,c(source("functions.R"),library("fastGHQuad")))
  Res = parallel::parLapply(cl, 1:simulation, my_fun)
  parallel::stopCluster(cl)

  for (i in 1:simulation) {

    Res_whole[k,i,] = Res[[i]]$whole
    Res_uni[k,i,] = Res[[i]]$uni
    Res_mMAS_apph_uni[k,i,] = Res[[i]]$mMAS_apph_uni
    Res_mMAS_xy_uni[k,i,] = Res[[i]]$mMAS_xy_uni
    Res_rMAS_xy_uni[k,i,] = Res[[i]]$rMAS_xy_uni
    Res_rMAS_apph_uni[k,i,] = Res[[i]]$rMAS_apph_uni

    Res_twhole[k,i] = Res[[i]]$twhole
    Res_tuni[k,i] = Res[[i]]$tuni
    Res_tmMAS_apph_uni[k,i] = Res[[i]]$tmMAS_apph_uni
    Res_tmMAS_xy_uni[k,i] = Res[[i]]$tmMAS_xy_uni
    Res_trMAS_xy_uni[k,i] = Res[[i]]$trMAS_xy_uni
    Res_trMAS_apph_uni[k,i] = Res[[i]]$trMAS_apph_uni


    Res_sopt[k,i,] = Res[[i]]$sopt
    Res_mMAS_apph_sopt[k,i,] = Res[[i]]$mMAS_apph_sopt
    Res_mMAS_xy_sopt[k,i,] = Res[[i]]$mMAS_xy_sopt
    Res_rMAS_xy_sopt[k,i,] = Res[[i]]$rMAS_xy_sopt
    Res_rMAS_apph_sopt[k,i,] = Res[[i]]$rMAS_apph_sopt

    Res_tsopt[k,i] = Res[[i]]$tsopt
    Res_tmMAS_apph_sopt[k,i] = Res[[i]]$tmMAS_apph_sopt
    Res_tmMAS_xy_sopt[k,i] = Res[[i]]$tmMAS_xy_sopt
    Res_trMAS_xy_sopt[k,i] = Res[[i]]$trMAS_xy_sopt
    Res_trMAS_apph_sopt[k,i] = Res[[i]]$trMAS_apph_sopt
  }


  whole_bias[k,] = colMeans(Res_whole[k,,])-c(1,theta0)
  whole_sd[k,] = sqrt(colMeans((Res_whole[k,,]-rep(1,simulation)%*%t(colMeans(Res_whole[k,,])))^2))

  uni_bias[k,] = colMeans(Res_uni[k,,])-c(1,theta0)
  uni_sd[k,] = sqrt(colMeans((Res_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_uni[k,,])))^2))

  mMAS_apph_uni_bias[k,] = colMeans(Res_mMAS_apph_uni[k,,])-c(1,theta0)
  mMAS_apph_uni_sd[k,] = sqrt(colMeans((Res_mMAS_apph_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_mMAS_apph_uni[k,,])))^2))
  mMAS_xy_uni_bias[k,] = colMeans(Res_mMAS_xy_uni[k,,])-c(1,theta0)
  mMAS_xy_uni_sd[k,] = sqrt(colMeans((Res_mMAS_xy_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_mMAS_xy_uni[k,,])))^2))

  rMAS_xy_uni_bias[k,] = colMeans(Res_rMAS_xy_uni[k,,])-c(1,theta0)
  rMAS_xy_uni_sd[k,] = sqrt(colMeans((Res_rMAS_xy_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_rMAS_xy_uni[k,,])))^2))
  rMAS_apph_uni_bias[k,] = colMeans(Res_rMAS_apph_uni[k,,])-c(1,theta0)
  rMAS_apph_uni_sd[k,] = sqrt(colMeans((Res_rMAS_apph_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_rMAS_apph_uni[k,,])))^2))

  twhole[k] = mean(Res_twhole[k,])
  tuni[k] = mean(Res_tuni[k,])
  tmMAS_apph_uni[k] = mean(Res_tmMAS_apph_uni[k,])
  tmMAS_xy_uni[k] = mean(Res_tmMAS_xy_uni[k,])
  trMAS_xy_uni[k] = mean(Res_trMAS_xy_uni[k,])
  trMAS_apph_uni[k] = mean(Res_trMAS_apph_uni[k,])

  sopt_bias[k,] = colMeans(Res_sopt[k,,])-c(1,theta0)
  sopt_sd[k,] = sqrt(colMeans((Res_sopt[k,,]-rep(1,simulation)%*%t(colMeans(Res_sopt[k,,])))^2))

  mMAS_apph_sopt_bias[k,] = colMeans(Res_mMAS_apph_sopt[k,,])-c(1,theta0)
  mMAS_apph_sopt_sd[k,] = sqrt(colMeans((Res_mMAS_apph_sopt[k,,]-rep(1,simulation)%*%t(colMeans(Res_mMAS_apph_sopt[k,,])))^2))
  mMAS_xy_sopt_bias[k,] = colMeans(Res_mMAS_xy_sopt[k,,])-c(1,theta0)
  mMAS_xy_sopt_sd[k,] = sqrt(colMeans((Res_mMAS_xy_sopt[k,,]-rep(1,simulation)%*%t(colMeans(Res_mMAS_xy_sopt[k,,])))^2))

  rMAS_xy_sopt_bias[k,] = colMeans(Res_rMAS_xy_sopt[k,,])-c(1,theta0)
  rMAS_xy_sopt_sd[k,] = sqrt(colMeans((Res_rMAS_xy_sopt[k,,]-rep(1,simulation)%*%t(colMeans(Res_rMAS_xy_sopt[k,,])))^2))
  rMAS_apph_sopt_bias[k,] = colMeans(Res_rMAS_apph_sopt[k,,])-c(1,theta0)
  rMAS_apph_sopt_sd[k,] = sqrt(colMeans((Res_rMAS_apph_sopt[k,,]-rep(1,simulation)%*%t(colMeans(Res_rMAS_apph_sopt[k,,])))^2))

  tsopt[k] = mean(Res_tsopt[k,])
  tmMAS_apph_sopt[k] = mean(Res_tmMAS_apph_sopt[k,])
  tmMAS_xy_sopt[k] = mean(Res_tmMAS_xy_sopt[k,])
  trMAS_xy_sopt[k] = mean(Res_trMAS_xy_sopt[k,])
  trMAS_apph_sopt[k] = mean(Res_trMAS_apph_sopt[k,])


  print("Bias of each dimension")
  res_bias = data.frame(whole = round(whole_bias[k,],3),
                        uni=round(uni_bias[k,],3),
                        mMAS_xy_uni=round(mMAS_xy_uni_bias[k,],3),
                        mMAS_apph_uni=round(mMAS_apph_uni_bias[k,],3),
                        rMAS_xy_uni=round(rMAS_xy_uni_bias[k,],3),
                        rMAS_apph_uni=round(rMAS_apph_uni_bias[k,],3),
                        sopt=round(sopt_bias[k,],3),
                        mMAS_xy_sopt=round(mMAS_xy_sopt_bias[k,],3),
                        mMAS_apph_sopt=round(mMAS_apph_sopt_bias[k,],3),
                        rMAS_xy_sopt=round(rMAS_xy_sopt_bias[k,],3),
                        rMAS_apph_sopt=round(rMAS_apph_sopt_bias[k,],3))
  print(res_bias)

  print("SD of each dimension")
  res_sd = data.frame(whole = round(whole_sd[k,],3),
                      uni=round(uni_sd[k,],3),
                      mMAS_xy_uni=round(mMAS_xy_uni_sd[k,],3),
                      mMAS_apph_uni=round(mMAS_apph_uni_sd[k,],3),
                      rMAS_xy_uni=round(rMAS_xy_uni_sd[k,],3),
                      rMAS_apph_uni=round(rMAS_apph_uni_sd[k,],3),
                      sopt=round(sopt_sd[k,],3),
                      mMAS_xy_sopt=round(mMAS_xy_sopt_sd[k,],3),
                      mMAS_apph_sopt=round(mMAS_apph_sopt_sd[k,],3),
                      rMAS_xy_sopt=round(rMAS_xy_sopt_sd[k,],3),
                      rMAS_apph_sopt=round(rMAS_apph_sopt_sd[k,],3))
  print(res_sd)


  print("computing time")
  res_time = data.frame(twhole = round(twhole[k],3),
                        tuni=round(tuni[k],3),
                        tmMAS_xy_uni=round(tmMAS_xy_uni[k],3),
                        tmMAS_apph_uni=round(tmMAS_apph_uni[k],3),
                        trMAS_xy_uni=round(trMAS_xy_uni[k],3),
                        trMAS_apph_uni=round(trMAS_apph_uni[k],3),
                        tsopt=round(tsopt[k],3),
                        tmMAS_xy_sopt=round(tmMAS_xy_sopt[k],3),
                        tmMAS_apph_sopt=round(tmMAS_apph_sopt[k],3),
                        trMAS_xy_sopt=round(trMAS_xy_sopt[k],3),
                        trMAS_apph_sopt=round(trMAS_apph_sopt[k],3))
  print(res_time)
}

time_ignore = proc.time()-tmp

print(time_ignore)

#save.image(file = "mMAS.RData")

