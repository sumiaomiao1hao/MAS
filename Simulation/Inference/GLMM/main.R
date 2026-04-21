rm(list = ls())
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
tmp = proc.time()
source("functions.R")
library(DIRECT)
library(fastGHQuad)
library(fastmatrix)
library(expm)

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

  start_theta = rep(0.5,dx+1) # Not zero initial values



  ############## Uniform estimation ################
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


  #################### MAS Inference ##########################################

  ################# h: (y, x) ##############

  ############# mMAS
  tmp = proc.time()
  theta_mMAS_xy_wht_uni =getGMM_mMAS_xy_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, id_uni, theta_wht_uni)
  time_mMAS_xy_wht_est_uni = proc.time()-tmp

  time_mMAS_xy_uni = time_wht_uni + time_mMAS_xy_wht_est_uni

  xsub = Xsub_uni
  xall = X
  ysub = Ysub_uni
  yall = Y
  pisub = UNIsub
  id = id_uni
  para_init = theta_wht_uni

  para1 = para_init[-1]
  para2 = para_init[1]
  ni = dim(ysub)[2]
  r_uni = dim(ysub)[1]
  rule10  <- gaussHermiteData(10)

  val1_nume = c()
  val1_deno = c()
  for(i in 1:r_uni){
    x = xsub[i,,]
    y = ysub[i,]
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
  psi_sigma = sum((1/(N*pisub))*val1)

  val2_part1 = matrix(0,r_uni,dx)
  for (j in 1:ni) {
    val2_part1 = val2_part1 + ysub[,j]*xsub[,,j]
  }

  val2_part2 = matrix(NA,r_uni,dx)
  for (i in 1:r_uni) {
    x = xsub[i,,]
    y = ysub[i,]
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

  psi_beta = colSums((1/(N*pisub))*val2)

  psi_sub = cbind(val1, val2)

  hxy = matrix(0,N,dx)
  for (j in 1:ni) {
    hxy = hxy + as.vector(yall[,j])*xall[,,j]
  }

  dh = dim(hxy)[2]
  mu_hat = colMeans(hxy)
  hxy_uni = hxy[id,]

  para1_plt = para_init[-1]
  para2_plt = para_init[1]

  ax_part = matrix(0,r_uni,ni)
  for (i in 1:r_uni) {
    ys = ysub[i,]
    xs = xsub[i,,]
    for (j in 1:ni) {
      fa <- function(u){
        z = exp(as.vector(para1%*%xs[,j])+sqrt(2)*para2*u)/(1+exp(as.vector(para1%*%xs[,j])+sqrt(2)*para2*u))
        return(z/sqrt(pi))
      }
      ax_part[i,j] = ghQuad(fa,rule10)
    }
  }
  ax = matrix(0,r_uni,dx)
  for (j in 1:ni) {
    ax = ax + as.vector(ax_part[,j])*xsub[,,j]
  }

  phi_sub = ax - matrix(rep(mu_hat,r_uni),r_uni,dh,byrow = T)

  U1_tilde = colSums((1/(N*pisub))*psi_sub)
  U2_tilde = colSums((1/pisub)*phi_sub)/N
  U_tilde = c(U1_tilde,U2_tilde)

  G1_tilde = -t((1/pisub)*psi_sub)%*%psi_sub/N#rbind(cbind(G1_11_tilde,t(G1_12_tilde)),cbind(G1_12_tilde,G1_22_tilde))

  ax_sigma_deriv1 = matrix(0,r_uni,ni)
  for (i in 1:r_uni) {
    ys = ysub[i,]
    xs = xsub[i,,]
    for (j in 1:ni) {
      fa <- function(u){
        z = sqrt(2)*u*exp(as.vector(para1%*%xs[,j])+sqrt(2)*para2*u)/((1+exp(as.vector(para1%*%xs[,j])+sqrt(2)*para2*u))^2)
        return(z/sqrt(pi))
      }
      ax_sigma_deriv1[i,j] = ghQuad(fa,rule10)
    }
  }
  G2_sigma_tilde1 = matrix(0,r_uni,dx)
  for (j in 1:ni) {
    G2_sigma_tilde1 = G2_sigma_tilde1 + ax_sigma_deriv1[,j]*xsub[,,j]
  }
  G2_sigma_tilde = colSums((1/pisub)*G2_sigma_tilde1)/N#rbind(cbind(G1_11_tilde,t(G1_12_tilde)),cbind(G1_12_tilde,G1_22_tilde))

  ax_beta_deriv1 = matrix(0,r_uni,ni)
  for (i in 1:r_uni) {
    ys = ysub[i,]
    xs = xsub[i,,]
    for (j in 1:ni) {
      fa <- function(u){
        z = exp(as.vector(para1%*%xs[,j])+sqrt(2)*para2*u)/((1+exp(as.vector(para1%*%xs[,j])+sqrt(2)*para2*u))^2)
        return(z/sqrt(pi))
      }
      ax_beta_deriv1[i,j] = ghQuad(fa,rule10)
    }
  }

  G2_beta_tilde = matrix(0,dx,dx)
  for (j in 1:ni) {
    G2_beta_tilde = G2_beta_tilde + t((1/pisub)*ax_beta_deriv1[,j]*xsub[,,j])%*%xsub[,,j]/N
  }

  G2_tilde = cbind(G2_sigma_tilde,t(G2_beta_tilde))

  GM = rbind(G1_tilde, G2_tilde)

  hmu = hxy_uni - matrix(rep(mu_hat,r_uni),r_uni,dh,byrow = T)
  Omega11_tilde = (n/N/N)*t(as.vector(1/pisub/pisub)*psi_sub)%*%(psi_sub)
  Omega12_tilde = (n/N/N)*t(as.vector(1/pisub)*psi_sub)%*%((1/pisub)*phi_sub-hmu)
  Omega22_tilde = (n/N/N)*t(as.vector(1/pisub/pisub)*phi_sub)%*%phi_sub-
    (n/N/N)*t(as.vector(1/pisub)*phi_sub)%*%hmu-
    (n/N/N)*t(as.vector(1/pisub)*hmu)%*%phi_sub+
    (n/N/N)*t(as.vector(1/pisub)*hmu)%*%hmu
  OmegaM = rbind(cbind(Omega11_tilde,Omega12_tilde),cbind(t(Omega12_tilde),Omega22_tilde))

  sd_mMAS_xy_uni = sqrt(diag(ginv(t(GM)%*%ginv(OmegaM)%*%GM))/n)
  mMAS_xy_CIL = theta_mMAS_xy_wht_uni - sd_mMAS_xy_uni*qnorm(0.975)
  mMAS_xy_CIU = theta_mMAS_xy_wht_uni - sd_mMAS_xy_uni*qnorm(0.025)

  ############# rMAS

  tmp = proc.time()
  theta_rMAS_xy_wht_uni =getGMM_rMAS_xy_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, id_uni, theta_wht_uni)
  time_rMAS_xy_wht_est_uni = proc.time()-tmp

  time_rMAS_xy_uni = time_wht_uni + time_rMAS_xy_wht_est_uni


  xsub = Xsub_uni
  xall = X
  ysub = Ysub_uni
  yall = Y
  pisub = UNIsub
  id = id_uni
  para_init = theta_wht_uni

  para1 = para_init[-1]
  para2 = para_init[1]
  ni = dim(ysub)[2]
  r_uni = dim(ysub)[1]
  rule10  <- gaussHermiteData(10)

  val1_nume = c()
  val1_deno = c()
  for(i in 1:r_uni){
    x = xsub[i,,]
    y = ysub[i,]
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
  psi_sigma = sum((1/(N*pisub))*val1)

  val2_part1 = matrix(0,r_uni,dx)
  for (j in 1:ni) {
    val2_part1 = val2_part1 + ysub[,j]*xsub[,,j]
  }

  val2_part2 = matrix(NA,r_uni,dx)
  for (i in 1:r_uni) {
    x = xsub[i,,]
    y = ysub[i,]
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

  psi_beta = colSums((1/(N*pisub))*val2)

  psi_sub = cbind(val1, val2)

  hxy = matrix(0,N,dx)
  for (j in 1:ni) {
    hxy = hxy + as.vector(yall[,j])*xall[,,j]
  }

  dh = dim(hxy)[2]
  mu_hat = colMeans(hxy)
  hxy_uni = hxy[id,]
  phi_sub = hxy_uni - matrix(rep(mu_hat,r_uni),r_uni,dh,byrow = T)

  G1_tilde = -t((1/pisub)*psi_sub)%*%psi_sub/N
  Omega11_tilde = (n/N/N)*t(as.vector(1/pisub/pisub)*psi_sub)%*%(psi_sub)
  Omega12_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*psi_sub)%*%phi_sub
  Omega22_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*phi_sub)%*%phi_sub

  sd_rMAS_xy_uni = sqrt(diag(ginv(G1_tilde)%*%(Omega11_tilde-Omega12_tilde%*%ginv(Omega22_tilde)%*%t(Omega12_tilde))%*%ginv(G1_tilde))/n)
  rMAS_xy_CIL = theta_rMAS_xy_wht_uni - sd_rMAS_xy_uni*qnorm(0.975)
  rMAS_xy_CIU = theta_rMAS_xy_wht_uni - sd_rMAS_xy_uni*qnorm(0.025)


  ################## OPT: Approximated h ##############


  tmp = proc.time()

  uni_0 = rep(n0/N,N)
  I_0 <- rbinom(1:N, 1, uni_0)
  id_0 = as.logical(I_0)
  Xsub_0 <- X[id_0,,]
  Ysub_0 <- Y[id_0,]
  UNIsub_0 = uni_0[id_0]

  time_sample_uni0 = proc.time()-tmp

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
    n = dim(Ysub_0)[1]
    ni = dim(Ysub_0)[2]
    hxy = matrix(0,n,dx+1)
    hxy1 = matrix(0,n,1)
    hxy2 = matrix(0,n,dx)
    l0_part = rep(0,n)
    l2_part1 = rep(0,n)
    l2_part2 = rep(0,n)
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
  xi = nlminb(start_theta,apph_fun,lower = c(0,rep(-Inf,dx)))$par
  time_hpp = proc.time() - tmp

  ##### mMAS_apph

  tmp = proc.time()
  theta_mMAS_apph_wht_uni = getGMM_mMAS_apph_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, id_uni, xi, theta_wht_uni)
  time_mMAS_apph_wht_est_uni = proc.time()-tmp
  time_mMAS_apph_uni = time_wht_uni + time_mMAS_apph_wht_est_uni

  xsub = Xsub_uni
  xall = X
  ysub = Ysub_uni
  yall = Y
  pisub = UNIsub
  id = id_uni
  para_init = theta_wht_uni

  para1 = para_init[-1]
  para2 = para_init[1]
  ni = dim(ysub)[2]
  r_uni = dim(ysub)[1]
  rule10  <- gaussHermiteData(10)

  val1_nume = c()
  val1_deno = c()
  for(i in 1:r_uni){
    x = xsub[i,,]
    y = ysub[i,]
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
  psi_sigma = sum((1/(N*pisub))*val1)

  val2_part1 = matrix(0,r_uni,dx)
  for (j in 1:ni) {
    val2_part1 = val2_part1 + ysub[,j]*xsub[,,j]
  }

  val2_part2 = matrix(NA,r_uni,dx)
  for (i in 1:r_uni) {
    x = xsub[i,,]
    y = ysub[i,]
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

  psi_beta = colSums((1/(N*pisub))*val2)

  psi_sub = cbind(val1, val2)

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

  dh = dim(hxy)[2]
  mu_hat = colMeans(hxy)
  hxy_uni = hxy[id,]

  yni = rbind(c(0,0,0),
              diag(c(1,1,1)),
              c(1,1,0),
              c(1,0,1),
              c(0,1,1),
              c(1,1,1))
  ax1_sigma_sub = rep(0,r_uni)
  for (k in 1:(2^ni)) {
    yk = yni[k,]
    l0_part = rep(0,r_uni)
    l2_part1 = rep(0,r_uni)
    l2_part2 = rep(0,r_uni)
    t1_part = rep(0,r_uni)
    for (j in 1:ni) {
      ya = yk[j]
      xa = xsub[,,j]
      l0_part  = l0_part + log(2)
      l2_part1  = l2_part1 + (ya-1/2)
      l2_part2  = l2_part2 + 1/4
      t1_part = t1_part + ya*xa%*%para1
    }
    l0 = exp(-l0_part)
    l2 = l0*(l2_part1^2 - l2_part2)
    t1 = exp(t1_part)
    ax1_sigma_part1 = rep(0,r_uni)
    for (i in 1:r_uni) {
      xa = xsub[i,,]
      fa1 <- function(u){
        z1 = 0
        for(j in 1:ni){
          z1 = z1 + (sqrt(2)*para2*yk[j]*u-log(1+exp(as.vector(para1%*%xa[,j])+sqrt(2)*para2*u)))
        }
        return(exp(z1)/sqrt(pi))
      }
      ax1_sigma_part1[i] = ghQuad(fa1,rule10)
    }
    ax1_sigma_sub = ax1_sigma_sub + (l2*para2_plt/(l0+l2*para2_plt^2/2))*t1*ax1_sigma_part1
  }

  ax_part1 = matrix(0,r_uni,dx)
  for (j in 1:ni) {
    yj = ysub[,j]
    xj = xsub[,,j]
    ax_part1 = ax_part1 + as.vector(exp(xj%*%para1_plt)/(1+exp(xj%*%para1_plt)))*xj
  }
  ax_part21 = matrix(0,r_uni,ni)
  for (i in 1:r_uni) {
    ys = ysub[i,]
    xs = xsub[i,,]
    for (j in 1:ni) {
      fa <- function(u){
        z = exp(as.vector(para1%*%xs[,j])+sqrt(2)*para2*u)/(1+exp(as.vector(para1%*%xs[,j])+sqrt(2)*para2*u))
        return(z/sqrt(pi))
      }
      ax_part21[i,j] = ghQuad(fa,rule10)
    }
  }
  ax_part2 = matrix(0,r_uni,dx)
  for (j in 1:ni) {
    ax_part2 = ax_part2 + as.vector(ax_part21[,j])*xsub[,,j]
  }
  ax = ax_part2 - ax_part1

  phi_sub_1 = ax1_sigma_sub - rep(mu_hat[1],r_uni)
  phi_sub_2 = ax - matrix(rep(mu_hat[-1],r_uni),r_uni,dh-1,byrow = T) #ax - matrix(rep(mu_hat[-1],r_uni),r_uni,dh-1,byrow = T)
  phi_sub = cbind(phi_sub_1,phi_sub_2)

  U1_tilde = c(psi_sigma,psi_beta)
  U2_tilde = colSums((1/pisub)*phi_sub)/N
  U_tilde = c(U1_tilde,U2_tilde)

  G1_tilde = -t((1/pisub)*psi_sub)%*%psi_sub/N#rbind(cbind(G1_11_tilde,t(G1_12_tilde)),cbind(G1_12_tilde,G1_22_tilde))
  G2_tilde = t((1/pisub)*hxy_uni)%*%psi_sub/N
  G_tilde= rbind(G1_tilde, G2_tilde)

  rrphi_sub = hxy_uni - matrix(rep(mu_hat,r_uni),r_uni,dh,byrow = T)
  Omegarr_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*rrphi_sub)%*%rrphi_sub

  hmu = hxy_uni - matrix(rep(mu_hat,r_uni),r_uni,dh,byrow = T)
  Omega11_tilde = (n/N/N)*t(as.vector(1/pisub/pisub)*psi_sub)%*%(psi_sub)
  Omega12_tilde = (n/N/N)*t(as.vector(1/pisub)*psi_sub)%*%((1/pisub)*phi_sub-hmu)
  Omega22_tilde = (n/N/N)*t(as.vector(1/pisub/pisub)*phi_sub)%*%phi_sub-
    (n/N/N)*t(as.vector(1/pisub)*phi_sub)%*%hmu-
    (n/N/N)*t(as.vector(1/pisub)*hmu)%*%phi_sub+
    (n/N/N)*t(as.vector(1/pisub)*hmu)%*%hmu  + (dx*log(dx,10)/n)*Omegarr_tilde

  Omega_tilde = rbind(cbind(Omega11_tilde,Omega12_tilde),cbind(t(Omega12_tilde),Omega22_tilde))

  sd_mMAS_apph_uni = sqrt(diag(ginv(t(G_tilde)%*%ginv(Omega_tilde)%*%G_tilde))/n)
  mMAS_apph_CIL = theta_mMAS_apph_wht_uni - sd_mMAS_apph_uni*qnorm(0.975)
  mMAS_apph_CIU = theta_mMAS_apph_wht_uni - sd_mMAS_apph_uni*qnorm(0.025)

  ##### rMAS_apph
  tmp = proc.time()
  theta_rMAS_apph_wht_uni = getGMM_rMAS_apph_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, id_uni, xi, theta_wht_uni)
  time_rMAS_apph_wht_est_uni = proc.time()-tmp

  time_rMAS_apph_uni = time_wht_uni + time_rMAS_apph_wht_est_uni


  xsub = Xsub_uni
  xall = X
  ysub = Ysub_uni
  yall = Y
  pisub = UNIsub
  id = id_uni
  para_init = theta_wht_uni

  para1 = para_init[-1]
  para2 = para_init[1]
  ni = dim(ysub)[2]
  r_uni = dim(ysub)[1]
  rule10  <- gaussHermiteData(10)

  val1_nume = c()
  val1_deno = c()
  for(i in 1:r_uni){
    x = xsub[i,,]
    y = ysub[i,]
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
  psi_sigma = sum((1/(N*pisub))*val1)

  val2_part1 = matrix(0,r_uni,dx)
  for (j in 1:ni) {
    val2_part1 = val2_part1 + ysub[,j]*xsub[,,j]
  }

  val2_part2 = matrix(NA,r_uni,dx)
  for (i in 1:r_uni) {
    x = xsub[i,,]
    y = ysub[i,]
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

  psi_beta = colSums((1/(N*pisub))*val2)

  psi_sub = cbind(val1, val2)

  # Theorem 3.5 in [Newey,1994]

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

  dh = dim(hxy)[2]
  mu_hat = colMeans(hxy)
  hxy_uni = hxy[id,]
  phi_sub = hxy_uni - matrix(rep(mu_hat,r_uni),r_uni,dh,byrow = T)
  G1_tilde = -t((1/pisub)*psi_sub)%*%psi_sub/N
  Omega11_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub))*psi_sub)%*%psi_sub
  Omega12_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*psi_sub)%*%phi_sub
  Omega22_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*phi_sub)%*%phi_sub

  sd_rMAS_apph_uni = sqrt(pmax(diag(ginv(G1_tilde)%*%((1+dx*log(dx,10)/n)*Omega11_tilde-Omega12_tilde%*%ginv(Omega22_tilde)%*%t(Omega12_tilde))%*%ginv(G1_tilde))/n,0))
  rMAS_apph_CIL = theta_rMAS_apph_wht_uni - sd_rMAS_apph_uni*qnorm(0.975)
  rMAS_apph_CIU = theta_rMAS_apph_wht_uni - sd_rMAS_apph_uni*qnorm(0.025)

  res = list(uni_est = theta_wht_uni,
             uni_time = time_wht_uni[[3]],
             mMAS_xy_est = theta_mMAS_xy_wht_uni,
             mMAS_xy_time = time_mMAS_xy_uni[[3]],
             mMAS_xy_sd = sd_mMAS_xy_uni,
             mMAS_xy_CIL = mMAS_xy_CIL,
             mMAS_xy_CIU = mMAS_xy_CIU,
             rMAS_xy_est = theta_rMAS_xy_wht_uni,
             rMAS_xy_time = time_rMAS_xy_uni[[3]],
             rMAS_xy_sd = sd_rMAS_xy_uni,
             rMAS_xy_CIL = rMAS_xy_CIL,
             rMAS_xy_CIU = rMAS_xy_CIU,
             mMAS_apph_est = theta_mMAS_apph_wht_uni,
             mMAS_apph_time = time_mMAS_apph_uni[[3]],
             mMAS_apph_sd = sd_mMAS_apph_uni,
             mMAS_apph_CIL = mMAS_apph_CIL,
             mMAS_apph_CIU = mMAS_apph_CIU,
             rMAS_apph_est = theta_rMAS_apph_wht_uni,
             rMAS_apph_time = time_rMAS_apph_uni[[3]],
             rMAS_apph_sd = sd_rMAS_apph_uni,
             rMAS_apph_CIL = rMAS_apph_CIL,
             rMAS_apph_CIU = rMAS_apph_CIU)

  return(res)
}


N = 1000000
nseq = c(1)*10000
n0 = 1000
dx = 31 # include intercept term
rho = 0

theta0 = c(0,rep(0.2,dx-1))

simulation = 100

dim_theta = length(theta0)+1
Res_uni_est = array(NA, c(length(nseq), simulation, dim_theta))
Res_uni_time = array(NA, c(length(nseq), simulation))
uni_bias = array(NA, c(length(nseq), dim_theta))
uni_sd = array(NA, c(length(nseq), dim_theta))
uni_rmse = array(NA, c(length(nseq), dim_theta))
uni_time = rep(NA, length(nseq))

Res_mMAS_apph_est = array(NA, c(length(nseq), simulation, dim_theta))
Res_mMAS_apph_esd = array(NA, c(length(nseq), simulation, dim_theta))
Res_mMAS_apph_time = array(NA, c(length(nseq), simulation))
Res_mMAS_apph_CIL = array(NA, c(length(nseq), simulation, dim_theta))
Res_mMAS_apph_CIU = array(NA, c(length(nseq), simulation, dim_theta))
mMAS_apph_bias = array(NA, c(length(nseq), dim_theta))
mMAS_apph_sd = array(NA, c(length(nseq), dim_theta))
mMAS_apph_rmse = array(NA, c(length(nseq), dim_theta))
mMAS_apph_time = rep(NA, length(nseq))
mMAS_apph_CP <- matrix(NA, length(nseq), dim_theta)
mMAS_apph_esd <- matrix(NA, length(nseq), dim_theta)

Res_mMAS_xy_est = array(NA, c(length(nseq), simulation, dim_theta))
Res_mMAS_xy_esd = array(NA, c(length(nseq), simulation, dim_theta))
Res_mMAS_xy_time = array(NA, c(length(nseq), simulation))
Res_mMAS_xy_CIL = array(NA, c(length(nseq), simulation, dim_theta))
Res_mMAS_xy_CIU = array(NA, c(length(nseq), simulation, dim_theta))
mMAS_xy_bias = array(NA, c(length(nseq), dim_theta))
mMAS_xy_sd = array(NA, c(length(nseq), dim_theta))
mMAS_xy_rmse = array(NA, c(length(nseq), dim_theta))
mMAS_xy_time = rep(NA, length(nseq))
mMAS_xy_CP <- matrix(NA, length(nseq), dim_theta)
mMAS_xy_esd <- matrix(NA, length(nseq), dim_theta)

Res_rMAS_xy_est = array(NA, c(length(nseq), simulation, dim_theta))
Res_rMAS_xy_esd = array(NA, c(length(nseq), simulation, dim_theta))
Res_rMAS_xy_time = array(NA, c(length(nseq), simulation))
Res_rMAS_xy_CIL = array(NA, c(length(nseq), simulation, dim_theta))
Res_rMAS_xy_CIU = array(NA, c(length(nseq), simulation, dim_theta))
rMAS_xy_bias = array(NA, c(length(nseq), dim_theta))
rMAS_xy_sd = array(NA, c(length(nseq), dim_theta))
rMAS_xy_rmse = array(NA, c(length(nseq), dim_theta))
rMAS_xy_time = rep(NA, length(nseq))
rMAS_xy_CP <- matrix(NA, length(nseq), dim_theta)
rMAS_xy_esd <- matrix(NA, length(nseq), dim_theta)

Res_rMAS_apph_est = array(NA, c(length(nseq), simulation, dim_theta))
Res_rMAS_apph_esd = array(NA, c(length(nseq), simulation, dim_theta))
Res_rMAS_apph_time = array(NA, c(length(nseq), simulation))
Res_rMAS_apph_CIL = array(NA, c(length(nseq), simulation, dim_theta))
Res_rMAS_apph_CIU = array(NA, c(length(nseq), simulation, dim_theta))
rMAS_apph_bias = array(NA, c(length(nseq), dim_theta))
rMAS_apph_sd = array(NA, c(length(nseq), dim_theta))
rMAS_apph_rmse = array(NA, c(length(nseq), dim_theta))
rMAS_apph_time = rep(NA, length(nseq))
rMAS_apph_CP <- matrix(NA, length(nseq), dim_theta)
rMAS_apph_esd <- matrix(NA, length(nseq), dim_theta)

for (k in 1:length(nseq)) {
  n = nseq[k]

  cl <<- parallel::makeCluster(50, setup_strategy = "sequential")
  parallel::clusterExport(cl, c("N","n","dx", "rho", "theta0","n0"))
  parallel::clusterEvalQ(cl,c(source("functions.R"),library("fastGHQuad")))
  Res = parallel::parLapply(cl, 1:simulation, my_fun)
  parallel::stopCluster(cl)

  for (i in 1:simulation) {

    Res_uni_est[k,i,] = Res[[i]]$uni_est
    Res_uni_time[k,i] = Res[[i]]$uni_time

    Res_mMAS_apph_est[k,i,] = Res[[i]]$mMAS_apph_est
    Res_mMAS_apph_time[k,i] = Res[[i]]$mMAS_apph_time
    Res_mMAS_apph_esd[k,i,] = Res[[i]]$mMAS_apph_sd
    Res_mMAS_apph_CIL[k,i,] = Res[[i]]$mMAS_apph_CIL
    Res_mMAS_apph_CIU[k,i,] = Res[[i]]$mMAS_apph_CIU

    Res_mMAS_xy_est[k,i,] = Res[[i]]$mMAS_xy_est
    Res_mMAS_xy_time[k,i] = Res[[i]]$mMAS_xy_time
    Res_mMAS_xy_esd[k,i,] = Res[[i]]$mMAS_xy_sd
    Res_mMAS_xy_CIL[k,i,] = Res[[i]]$mMAS_xy_CIL
    Res_mMAS_xy_CIU[k,i,] = Res[[i]]$mMAS_xy_CIU


    Res_rMAS_xy_est[k,i,] = Res[[i]]$rMAS_xy_est
    Res_rMAS_xy_time[k,i] = Res[[i]]$rMAS_xy_time
    Res_rMAS_xy_esd[k,i,] = Res[[i]]$rMAS_xy_sd
    Res_rMAS_xy_CIL[k,i,] = Res[[i]]$rMAS_xy_CIL
    Res_rMAS_xy_CIU[k,i,] = Res[[i]]$rMAS_xy_CIU

    Res_rMAS_apph_est[k,i,] = Res[[i]]$rMAS_apph_est
    Res_rMAS_apph_time[k,i] = Res[[i]]$rMAS_apph_time
    Res_rMAS_apph_esd[k,i,] = Res[[i]]$rMAS_apph_sd
    Res_rMAS_apph_CIL[k,i,] = Res[[i]]$rMAS_apph_CIL
    Res_rMAS_apph_CIU[k,i,] = Res[[i]]$rMAS_apph_CIU
  }

  uni_bias[k,] = colMeans(Res_uni_est[k,,])-c(1,theta0)
  uni_sd[k,] = sqrt(colMeans((Res_uni_est[k,,]-rep(1,simulation)%*%t(colMeans(Res_uni_est[k,,])))^2))
  uni_rmse[k,] = sqrt(colMeans((Res_uni_est[k,,]-rep(1,simulation)%*%t(c(1,theta0)))^2))
  uni_time[k] = mean(Res_uni_time[k,])

  mMAS_xy_CP[k,] = colMeans((rep(1,simulation)%*%t(c(1,theta0))<Res_mMAS_xy_CIU[k,,])&(rep(1,simulation)%*%t(c(1,theta0))>Res_mMAS_xy_CIL[k,,]))
  mMAS_xy_esd[k,] = colMeans(Res_mMAS_xy_esd[k,,])
  mMAS_xy_bias[k,] = colMeans(Res_mMAS_xy_est[k,,])-c(1,theta0)
  mMAS_xy_sd[k,] = sqrt(colMeans((Res_mMAS_xy_est[k,,]-rep(1,simulation)%*%t(colMeans(Res_mMAS_xy_est[k,,])))^2))
  mMAS_xy_rmse[k,] = sqrt(colMeans((Res_mMAS_xy_est[k,,]-rep(1,simulation)%*%t(c(1,theta0)))^2))
  mMAS_xy_time[k] = mean(Res_mMAS_xy_time[k,])

  mMAS_apph_CP[k,] = colMeans((rep(1,simulation)%*%t(c(1,theta0))<Res_mMAS_apph_CIU[k,,])&(rep(1,simulation)%*%t(c(1,theta0))>Res_mMAS_apph_CIL[k,,]))
  mMAS_apph_esd[k,] = colMeans(Res_mMAS_apph_esd[k,,])
  mMAS_apph_bias[k,] = colMeans(Res_mMAS_apph_est[k,,])-c(1,theta0)
  mMAS_apph_sd[k,] = sqrt(colMeans((Res_mMAS_apph_est[k,,]-rep(1,simulation)%*%t(colMeans(Res_mMAS_apph_est[k,,])))^2))
  mMAS_apph_rmse[k,] = sqrt(colMeans((Res_mMAS_apph_est[k,,]-rep(1,simulation)%*%t(c(1,theta0)))^2))
  mMAS_apph_time[k] = mean(Res_mMAS_apph_time[k,])

  rMAS_xy_CP[k,] = colMeans((rep(1,simulation)%*%t(c(1,theta0))<Res_rMAS_xy_CIU[k,,])&(rep(1,simulation)%*%t(c(1,theta0))>Res_rMAS_xy_CIL[k,,]))
  rMAS_xy_esd[k,] = colMeans(Res_rMAS_xy_esd[k,,])
  rMAS_xy_bias[k,] = colMeans(Res_rMAS_xy_est[k,,])-c(1,theta0)
  rMAS_xy_sd[k,] = sqrt(colMeans((Res_rMAS_xy_est[k,,]-rep(1,simulation)%*%t(colMeans(Res_rMAS_xy_est[k,,])))^2))
  rMAS_xy_rmse[k,] = sqrt(colMeans((Res_rMAS_xy_est[k,,]-rep(1,simulation)%*%t(c(1,theta0)))^2))
  rMAS_xy_time[k] = mean(Res_rMAS_xy_time[k,])

  rMAS_apph_CP[k,] = colMeans((rep(1,simulation)%*%t(c(1,theta0))<Res_rMAS_apph_CIU[k,,])&(rep(1,simulation)%*%t(c(1,theta0))>Res_rMAS_apph_CIL[k,,]))
  rMAS_apph_esd[k,] = colMeans(Res_rMAS_apph_esd[k,,])
  rMAS_apph_bias[k,] = colMeans(Res_rMAS_apph_est[k,,])-c(1,theta0)
  rMAS_apph_sd[k,] = sqrt(colMeans((Res_rMAS_apph_est[k,,]-rep(1,simulation)%*%t(colMeans(Res_rMAS_apph_est[k,,])))^2))
  rMAS_apph_rmse[k,] = sqrt(colMeans((Res_rMAS_apph_est[k,,]-rep(1,simulation)%*%t(c(1,theta0)))^2))
  rMAS_apph_time[k] = mean(Res_rMAS_apph_time[k,])


  print("CP of each dimension")
  res_cp = data.frame(mMAS_apph_uni=round(mMAS_apph_CP[k,],4),
                      mMAS_xy_uni=round(mMAS_xy_CP[k,],4),
                      rMAS_apph_uni=round(rMAS_apph_CP[k,],4),
                      rMAS_xy_uni=round(rMAS_xy_CP[k,],4))
  print(res_cp)


  print("Bias of each dimension")
  res_bias = data.frame(uni=round(uni_bias[k,],4),
                        mMAS_apph=round(mMAS_apph_bias[k,],4),
                        mMAS_xy=round(mMAS_xy_bias[k,],4),
                        rMAS_apph=round(rMAS_apph_bias[k,],4),
                        rMAS_xy=round(rMAS_xy_bias[k,],4))
  print(res_bias)

  print("SD of each dimension")
  res_sd = data.frame(uni=round(uni_sd[k,],4),
                      mMAS_apph_sd=round(mMAS_apph_sd[k,],4),
                      mMAS_apph_esd=round(mMAS_apph_esd[k,],4),
                      mMAS_xy_sd=round(mMAS_xy_sd[k,],4),
                      mMAS_xy_esd=round(mMAS_xy_esd[k,],4),
                      rMAS_apph_sd=round(rMAS_apph_sd[k,],4),
                      rMAS_apph_esd=round(rMAS_apph_esd[k,],4),
                      rMAS_xy_sd=round(rMAS_xy_sd[k,],4),
                      rMAS_xy_esd=round(rMAS_xy_esd[k,],4))
  print(res_sd)


}

time_ignore = proc.time()-tmp

print(time_ignore)

#save.image(file = "MAS.RData")
