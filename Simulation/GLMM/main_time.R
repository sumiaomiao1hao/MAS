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
  
  
  ########################### Uniform estimation ###################################
  tmp = proc.time()
  
  uni = rep(n/N,N)
  I <- rbinom(1:N, 1, uni)
  id_uni = as.logical(I)
  Xsub_uni <- X[id_uni,,]
  Ysub_uni <- Y[id_uni,]
  UNIsub = uni[id_uni]
  time_sample_uni = proc.time()-tmp
  
  tmp = proc.time()
  theta_wht_uni = getMLE_wht_Logit(Xsub_uni, Ysub_uni, UNIsub, start_theta)
  time_wht_est_uni = proc.time()-tmp
  
  time_wht_uni = time_sample_uni  + time_wht_est_uni
  
  
  ###### Pilot sample ############
  tmp = proc.time()
  
  uni_0 = rep(n0/N,N)
  I_0 <- rbinom(1:N, 1, uni_0)
  id_0 = as.logical(I_0)
  Xsub_0 <- X[id_0,,]
  Ysub_0 <- Y[id_0,]
  UNIsub_0 = uni_0[id_0]
  
  time_sample_uni0 = proc.time()-tmp
  
  ################## OPT: Approximated h ##############
  
  tmp = proc.time()
  para1 = theta_wht_uni[-1]
  para2 = theta_wht_uni[1]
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
  xi = nlminb(start_theta,apph_fun,lower = c(0,rep(-Inf,dx)))$par
  time_happ = proc.time() - tmp
  
  ########## MAS estimation
  
  tmp = proc.time()
  theta_mMAS_xy_wht_uni =getGMM_mMAS_xy_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, id_uni, theta_wht_uni)
  time_mMAS_xy_wht_est_uni = proc.time()-tmp
  
  time_mMAS_xy_uni = time_wht_uni + time_mMAS_xy_wht_est_uni
  
  tmp = proc.time()
  theta_rMAS_xy_wht_uni = getGMM_rMAS_xy_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, id_uni, theta_wht_uni)
  time_rMAS_xy_wht_est_uni = proc.time()-tmp
  
  time_rMAS_xy_uni = time_wht_uni + time_rMAS_xy_wht_est_uni
  
  tmp = proc.time()
  theta_mMAS_apph_wht_uni = getGMM_mMAS_apph_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, id_uni, xi, theta_wht_uni)
  time_mMAS_apph_wht_est_uni = proc.time()-tmp
  
  time_mMAS_apph_uni = time_wht_uni + time_sample_uni0 + time_happ + time_mMAS_apph_wht_est_uni 
  
  tmp = proc.time()
  theta_rMAS_apph_wht_uni = getGMM_rMAS_apph_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, id_uni, xi, theta_wht_uni)
  time_rMAS_apph_wht_est_uni = proc.time()-tmp
  
  time_rMAS_apph_uni = time_wht_uni + time_sample_uni0 + time_happ + time_rMAS_apph_wht_est_uni
  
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
             trMAS_apph_uni = time_rMAS_apph_uni[[3]])
  
  return(res)
}

N = 1000000
n = 10000#100,1000,10000; whole data based estimator runs only for one n
n0 = 1000
dx = 31 # include intercept term
rho = 0
simulation = 5

theta0 = c(0,rep(0.2,dx-1))
# 
# res = list()
# for (i in 1:500) {
#   res[[i]] = my_fun(i)
#   print(i)
# }

dim_theta = length(theta0)+1
Res_whole = matrix(NA, simulation, dim_theta)
Res_uni = matrix(NA, simulation, dim_theta)
Res_mMAS_apph_uni = matrix(NA, simulation, dim_theta)
Res_mMAS_xy_uni = matrix(NA, simulation, dim_theta)
Res_rMAS_xy_uni = matrix(NA, simulation, dim_theta)
Res_rMAS_apph_uni = matrix(NA, simulation, dim_theta)

Res_twhole = rep(NA,simulation)
Res_tuni = rep(NA,simulation)
Res_tmMAS_apph_uni = rep(NA,simulation)
Res_tmMAS_xy_uni = rep(NA,simulation)
Res_trMAS_xy_uni = rep(NA,simulation)
Res_trMAS_apph_uni = rep(NA,simulation)

Res = list()

for (i in 1:simulation) {
  
  Res[[i]] = my_fun(i)
  
  Res_whole[i,] = Res[[i]]$whole
  Res_uni[i,] = Res[[i]]$uni
  Res_mMAS_apph_uni[i,] = Res[[i]]$mMAS_apph_uni
  Res_mMAS_xy_uni[i,] = Res[[i]]$mMAS_xy_uni
  Res_rMAS_xy_uni[i,] = Res[[i]]$rMAS_xy_uni
  Res_rMAS_apph_uni[i,] = Res[[i]]$rMAS_apph_uni
  
  Res_twhole[i] = Res[[i]]$twhole
  Res_tuni[i] = Res[[i]]$tuni
  Res_tmMAS_apph_uni[i] = Res[[i]]$tmMAS_apph_uni
  Res_tmMAS_xy_uni[i] = Res[[i]]$tmMAS_xy_uni
  Res_trMAS_xy_uni[i] = Res[[i]]$trMAS_xy_uni
  Res_trMAS_apph_uni[i] = Res[[i]]$trMAS_apph_uni
  
  
}

whole_bias = colMeans(Res_whole)-c(1,theta0)
whole_sd = sqrt(colMeans((Res_whole-rep(1,simulation)%*%t(colMeans(Res_whole)))^2))

uni_bias = colMeans(Res_uni)-c(1,theta0)
uni_sd = sqrt(colMeans((Res_uni-rep(1,simulation)%*%t(colMeans(Res_uni)))^2))

mMAS_apph_uni_bias = colMeans(Res_mMAS_apph_uni)-c(1,theta0)
mMAS_apph_uni_sd = sqrt(colMeans((Res_mMAS_apph_uni-rep(1,simulation)%*%t(colMeans(Res_mMAS_apph_uni)))^2))
mMAS_xy_uni_bias = colMeans(Res_mMAS_xy_uni)-c(1,theta0)
mMAS_xy_uni_sd = sqrt(colMeans((Res_mMAS_xy_uni-rep(1,simulation)%*%t(colMeans(Res_mMAS_xy_uni)))^2))

rMAS_xy_uni_bias = colMeans(Res_rMAS_xy_uni)-c(1,theta0)
rMAS_xy_uni_sd = sqrt(colMeans((Res_rMAS_xy_uni-rep(1,simulation)%*%t(colMeans(Res_rMAS_xy_uni)))^2))
rMAS_apph_uni_bias = colMeans(Res_rMAS_apph_uni)-c(1,theta0)
rMAS_apph_uni_sd = sqrt(colMeans((Res_rMAS_apph_uni-rep(1,simulation)%*%t(colMeans(Res_rMAS_apph_uni)))^2))

twhole = mean(Res_twhole)
tuni = mean(Res_tuni)
tmMAS_apph_uni = mean(Res_tmMAS_apph_uni)
tmMAS_xy_uni = mean(Res_tmMAS_xy_uni)
trMAS_xy_uni = mean(Res_trMAS_xy_uni)
trMAS_apph_uni = mean(Res_trMAS_apph_uni)


print("Bias of each dimension")
res_bias = data.frame(whole = round(whole_bias,3),
                      uni=round(uni_bias,3),
                      mMAS_xy_uni=round(mMAS_xy_uni_bias,3),
                      mMAS_apph_uni=round(mMAS_apph_uni_bias,3),
                      rMAS_xy_uni=round(rMAS_xy_uni_bias,3),
                      rMAS_apph_uni=round(rMAS_apph_uni_bias,3))
print(res_bias)

print("SD of each dimension")
res_sd = data.frame(whole = round(whole_sd,3),
                    uni=round(uni_sd,3),
                    mMAS_xy_uni=round(mMAS_xy_uni_sd,3),
                    mMAS_apph_uni=round(mMAS_apph_uni_sd,3),
                    rMAS_xy_uni=round(rMAS_xy_uni_sd,3),
                    rMAS_apph_uni=round(rMAS_apph_uni_sd,3))
print(res_sd)


print("computing time")
res_time = data.frame(twhole = round(twhole,3),
                      tuni=round(tuni,3),
                      tmMAS_xy_uni=round(tmMAS_xy_uni,3),
                      tmMAS_apph_uni=round(tmMAS_apph_uni,3),
                      trMAS_xy_uni=round(trMAS_xy_uni,3),
                      trMAS_apph_uni=round(trMAS_apph_uni,3))
print(res_time)

time_ignore = proc.time()-tmp

print(time_ignore)

#save.image(file = "mMAS.RData")

