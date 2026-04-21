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
  theta_rMAS_xy_wht_uni = getGMM_rMAS_xy_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, id_uni, theta_wht_uni)
  time_rMAS_xy_wht_est_uni = proc.time()-tmp

  time_rMAS_xy_uni = time_wht_uni + time_rMAS_xy_wht_est_uni


  tmp = proc.time()
  theta_rMAS_opth_wht_uni = getGMM_rMAS_opth_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, id_uni, theta_wht_uni)
  time_rMAS_opth_wht_est_uni = proc.time()-tmp

  time_rMAS_opth_uni = time_wht_uni + time_rMAS_opth_wht_est_uni


  ################### Normal dist CI ####################
  y = Y
  x = X
  ysub = Ysub_uni
  xsub = Xsub_uni
  para_plt = theta_wht_uni
  id = id_uni
  pisub = UNIsub

  r_uni = length(ysub)
  hxy = as.vector(y)*(x)
  dh = dim(hxy)[2]
  mu_hat = colMeans(hxy)
  psi_sub = as.vector(ysub-exp(xsub%*%para_plt)/(1+exp(xsub%*%para_plt)))*xsub
  hxy_sub = hxy[id,]
  phi_sub = hxy_sub - matrix(rep(mu_hat,r_uni),r_uni,dh,byrow = T)
  g = cbind(psi_sub,phi_sub)

  U_tilde = colSums((1/(N*pisub))*g)

  G1_tilde = -(t(as.vector((1/pisub)*(exp(xsub%*%para_plt)/((1+exp(xsub%*%para_plt))^2)))*xsub)%*%xsub)/N
  Omega11_tilde = (n/N/N)*t(as.vector(1/pisub/pisub)*psi_sub)%*%psi_sub
  Omega12_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*psi_sub)%*%phi_sub
  Omega22_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*phi_sub)%*%phi_sub

  UNI_sd = sqrt(diag(ginv(Omega11_tilde))/n)
  UNI_CIL = theta_wht_uni - UNI_sd*qnorm(0.975)
  UNI_CIU = theta_wht_uni - UNI_sd*qnorm(0.025)

  rMAS_xy_sd = sqrt(diag(ginv(G1_tilde)%*%(Omega11_tilde-Omega12_tilde%*%ginv(Omega22_tilde)%*%t(Omega12_tilde))%*%ginv(G1_tilde))/n)
  rMAS_xy_CIL = theta_rMAS_xy_wht_uni - rMAS_xy_sd*qnorm(0.975)
  rMAS_xy_CIU = theta_rMAS_xy_wht_uni - rMAS_xy_sd*qnorm(0.025)

  ################### Non-Normal dist CI ###############
  psi_sub = as.vector(Ysub_uni-exp(Xsub_uni%*%theta_wht_uni)/(1+exp(Xsub_uni%*%theta_wht_uni)))*Xsub_uni

  V11 = (n/N)*sum((1/UNIsub-1)/UNIsub)/N
  V22 = t(as.vector(1/UNIsub)*psi_sub)%*%(psi_sub)/N
  V33 = (n/N)*t(as.vector(1/UNIsub/UNIsub)*psi_sub)%*%(psi_sub)/N
  fdpsi <- function(x){
    mat = -as.vector((exp(x%*%theta_wht_uni)/((1+exp(x%*%theta_wht_uni))^2)))*x%*%t(x)
    return(mat[upper.tri(mat, diag = TRUE)])
  }
  Vec_dpsi = t(unlist(apply(Xsub_uni, 1, fdpsi)))
  V44 = t(as.vector(1/UNIsub)*Vec_dpsi)%*%Vec_dpsi/N - (colSums(as.vector(1/UNIsub)*Vec_dpsi)/N)%*%t(colSums(as.vector(1/UNIsub)*Vec_dpsi)/N)
  V55 = (n/N)*(t(as.vector(1/UNIsub/UNIsub)*Vec_dpsi)%*%Vec_dpsi/N - (colSums(as.vector(1/UNIsub)*Vec_dpsi)/N)%*%t(colSums(as.vector(1/UNIsub)*Vec_dpsi)/N))

  V12 = rep(0,dx)
  V13 = (n/N)*colSums(as.vector((1/UNIsub-1)/UNIsub)*psi_sub)/N
  V14 = rep(0,dim(Vec_dpsi)[2])
  V15 = (n/N)*colSums(as.vector((1/UNIsub-1)/UNIsub)*Vec_dpsi)/N

  V23 = sqrt(n/N)*t(as.vector(1/UNIsub)*psi_sub)%*%(psi_sub)/N
  V24 = t(as.vector(1/UNIsub)*psi_sub)%*%(Vec_dpsi)/N
  V25 = sqrt(n/N)*t(as.vector(1/UNIsub)*psi_sub)%*%(Vec_dpsi)/N

  V34 = V25
  V35 = (n/N)*t(as.vector(1/UNIsub/UNIsub)*psi_sub)%*%(Vec_dpsi)/N

  V45 = sqrt(n/N)*(t(as.vector(1/UNIsub)*Vec_dpsi)%*%(Vec_dpsi)/N-(colSums(as.vector(1/UNIsub)*Vec_dpsi)/N)%*%t(colSums(as.vector(1/UNIsub)*Vec_dpsi)/N))

  V = rbind(cbind(V11,t(V12),t(V13),t(V14),t(V15)),
            cbind(V12,V22,V23,V24,V25),
            cbind(V13,t(V23),V33,V34,V35),
            cbind(V14,t(V24),t(V34),V44,V45),
            cbind(V15,t(V25),t(V35),t(V45),V55))
  eigen(V)$value
  Decomp_V = eigen(V)
  sel <- Decomp_V$values >=1e-8
  TV <- Decomp_V$vectors[, sel]
  sqrtV <- TV %*% diag(sqrt(Decomp_V$values[sel])) %*% t(TV)

  Omega22 = (n/N)*t(as.vector(1/UNIsub)*psi_sub)%*%psi_sub/N
  G1 = -(t(as.vector((1/UNIsub)*(exp(Xsub_uni%*%theta_wht_uni)/((1+exp(Xsub_uni%*%theta_wht_uni))^2)))*Xsub_uni)%*%Xsub_uni)/N
  psi_dd = matrix(0,dx,dx^2)
  for (j in 1:length(Ysub_uni)) {
    psi_dd = psi_dd + (1/UNIsub[j])*kronecker.prod(Xsub_uni[j,]%*%t(Xsub_uni[j,]),as.vector(((exp(Xsub_uni[j,]%*%theta_wht_uni))^3-exp(Xsub_uni[j,]%*%theta_wht_uni))
                                                                                            /((1+exp(Xsub_uni[j,]%*%theta_wht_uni))^4))*t(Xsub_uni[j,]))/N
  }

  ns = 1000
  US = t(sqrtV%*%t(MASS::mvrnorm(ns, rep(0, 1+3*dx+dx^2), diag(rep(1,1+3*dx+dx^2)))))
  LS_US = matrix(NA,ns,dx)
  for (j in 1:ns) {
    U1 = US[j,1]
    U2 = US[j,2:(dx+1)]
    U3 = US[j,(dx+2):(2*dx+1)]
    U4 = US[j,(2*dx+2):(3*dx+1+(dx^2-dx)/2)]
    U5 = US[j,(3*dx+2+(dx^2-dx)/2):(1+3*dx+dx^2)]
    vec_upper = U4
    mat_rec <- matrix(0, dx, dx)
    mat_rec[upper.tri(mat_rec, diag = TRUE)] <- vec_upper
    mat_rec[lower.tri(mat_rec)] <- t(mat_rec)[lower.tri(mat_rec)]
    mat_U4 = mat_rec
    vec_upper = U5
    mat_rec <- matrix(0, dx, dx)
    mat_rec[upper.tri(mat_rec, diag = TRUE)] <- vec_upper
    mat_rec[lower.tri(mat_rec)] <- t(mat_rec)[lower.tri(mat_rec)]
    mat_U5 = mat_rec

    LS_US[j,] = -(min(n,sqrt(N))/sqrt(N))*ginv(G1)%*%U2+
      (min(n,sqrt(N))/n)*ginv(G1)%*%(U1*U3)+
      (min(n,sqrt(N))/n)*ginv(G1)%*%(psi_dd/2)%*%kronecker.prod(ginv(G1)%*%U3,ginv(G1)%*%U3)-
      (min(n,sqrt(N))/n)*ginv(G1)%*%mat_U5%*%ginv(G1)%*%U3-
      (min(n,sqrt(N))/n)*ginv(G1)%*%(U3%*%t(colSums(as.vector((n/N)*(1/UNIsub)/UNIsub)%*%psi_sub)/N))%*%ginv(Omega22)%*%U3
  }

  rMAS_opth_CIL = theta_rMAS_opth_wht_uni - apply(LS_US,2,function(x)quantile(x,0.975))/min(n,sqrt(N))
  rMAS_opth_CIU = theta_rMAS_opth_wht_uni - apply(LS_US,2,function(x)quantile(x,0.025))/min(n,sqrt(N))
  rMAS_opth_sd = apply(LS_US,2,sd)/min(n,sqrt(N))

  ##############################################################
  tmp = proc.time()
  theta_wht_uni = getMLE_wht_Logit(Xsub_uni, Ysub_uni, UNIsub, start_theta)
  time_wht_est_uni = proc.time()-tmp

  time_wht_uni = time_sample_uni + time_wht_est_uni

  tmp = proc.time()
  theta_mMAS_xy_wht_uni = getGMM_mMAS_xy_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, id_uni, theta_wht_uni)
  time_mMAS_xy_wht_est_uni = proc.time()-tmp

  time_mMAS_xy_uni = time_wht_uni + time_mMAS_xy_wht_est_uni

  tmp = proc.time()
  theta_mMAS_opth_wht_uni = getGMM_mMAS_opth_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, id_uni, theta_wht_uni)
  time_mMAS_opth_wht_est_uni = proc.time()-tmp

  time_mMAS_opth_uni = time_wht_uni + time_mMAS_opth_wht_est_uni
  ################### Normal dist CI ####################
  y = Y
  x = X
  ysub = Ysub_uni
  xsub = Xsub_uni
  para_plt = theta_wht_uni
  id = id_uni
  pisub = UNIsub

  r_uni = length(ysub)
  hxy = as.vector(y)*(x)
  dh = dim(hxy)[2]
  mu_hat = colMeans(hxy)
  psi_sub = as.vector(ysub-exp(xsub%*%para_plt)/(1+exp(xsub%*%para_plt)))*xsub
  ax = as.vector(exp(xsub%*%para_plt)/(1+exp(xsub%*%para_plt)))*(xsub)  # hxy
  phi_sub = ax - matrix(rep(mu_hat,r_uni),r_uni,dh,byrow = T)
  g = cbind(psi_sub,phi_sub)
  hxy_sub = hxy[id,]
  U_tilde = colSums((1/(N*pisub))*g)

  A1 = -(t(as.vector((1/pisub)*(exp(xsub%*%para_plt)/((1+exp(xsub%*%para_plt))^2)))*xsub)%*%xsub)/N
  A2 = (t(as.vector((1/pisub)*(exp(xsub%*%para_plt)/((1+exp(xsub%*%para_plt))^2)))*xsub)%*%(xsub))/N
  G_tilde = rbind(A1, t(A2))
  # [Newey,1994,p2150]

  hmu = hxy_sub - matrix(rep(mu_hat,r_uni),r_uni,dh,byrow = T)
  Omega11_tilde = (n/N/N)*t(as.vector(1/pisub/pisub)*psi_sub)%*%(psi_sub)
  Omega12_tilde = (n/N/N)*t(as.vector(1/pisub)*psi_sub)%*%((1/pisub)*phi_sub-hmu)
  Omega22_tilde = (n/N/N)*t(as.vector(1/pisub/pisub)*phi_sub)%*%phi_sub-
    (n/N/N)*t(as.vector(1/pisub)*phi_sub)%*%hmu-
    (n/N/N)*t(as.vector(1/pisub)*hmu)%*%phi_sub+
    (n/N/N)*t(as.vector(1/pisub)*hmu)%*%hmu
  Omega_tilde = rbind(cbind(Omega11_tilde,Omega12_tilde),cbind(t(Omega12_tilde),Omega22_tilde))

  UNI_sd = sqrt(diag(ginv(Omega11_tilde))/n)
  UNI_CIL = theta_wht_uni - UNI_sd*qnorm(0.975)
  UNI_CIU = theta_wht_uni - UNI_sd*qnorm(0.025)

  mMAS_xy_sd = sqrt(diag(ginv(t(G_tilde)%*%ginv(Omega_tilde)%*%G_tilde))/n)
  mMAS_xy_CIL = theta_mMAS_xy_wht_uni - mMAS_xy_sd*qnorm(0.975)
  mMAS_xy_CIU = theta_mMAS_xy_wht_uni - mMAS_xy_sd*qnorm(0.025)

  ################### Non-Normal dist CI ###############
  psi_sub = as.vector(Ysub_uni-exp(Xsub_uni%*%theta_wht_uni)/(1+exp(Xsub_uni%*%theta_wht_uni)))*Xsub_uni

  #V11 = (n/N)*sum((1/UNIsub-1)/UNIsub)/N
  V22 = t(as.vector(1/UNIsub)*psi_sub)%*%(psi_sub)/N
  V33 = (n/N)*t(as.vector(1/UNIsub/UNIsub)*psi_sub)%*%(psi_sub)/N
  fdpsi <- function(x){
    mat = -as.vector((exp(x%*%theta_wht_uni)/((1+exp(x%*%theta_wht_uni))^2)))*x%*%t(x)
    return(mat[upper.tri(mat, diag = TRUE)])
  }
  Vec_dpsi = t(unlist(apply(Xsub_uni, 1, fdpsi)))
  #V44 = t(as.vector(1/UNIsub)*Vec_dpsi)%*%Vec_dpsi/N - (colSums(as.vector(1/UNIsub)*Vec_dpsi)/N)%*%t(colSums(as.vector(1/UNIsub)*Vec_dpsi)/N)
  #V55 = (n/N)*(t(as.vector(1/UNIsub/UNIsub)*Vec_dpsi)%*%Vec_dpsi/N - (colSums(as.vector(1/UNIsub)*Vec_dpsi)/N)%*%t(colSums(as.vector(1/UNIsub)*Vec_dpsi)/N))
  fpsi2 <- function(x){
    mat = x%*%t(x)
    return(mat[upper.tri(mat, diag = TRUE)])
  }
  Vec_psi2 = t(unlist(apply(psi_sub, 1, fpsi2)))
  V66 = (n/N)*(t(as.vector(1/UNIsub/UNIsub)*Vec_psi2)%*%Vec_psi2/N - (colSums(as.vector(1/UNIsub)*Vec_psi2)/N)%*%t(colSums(as.vector(1/UNIsub)*Vec_psi2)/N))
  V77 = (n/N)*(t(as.vector(((n/N)*(n/N)/UNIsub/UNIsub)/UNIsub/UNIsub)*Vec_psi2)%*%Vec_psi2/N - (colSums(as.vector((n/N)/UNIsub/UNIsub)*Vec_psi2)/N)%*%t(colSums(as.vector((n/N)/UNIsub/UNIsub)*Vec_psi2)/N))

  #V12 = rep(0,dx)
  #V13 = (n/N)*colSums(as.vector((1/UNIsub-1)/UNIsub)*psi_sub)/N
  #V14 = rep(0,dim(Vec_dpsi)[2])
  #V15 = (n/N)*colSums(as.vector((1/UNIsub-1)/UNIsub)*Vec_dpsi)/N
  #V16 = (n/N)*colSums(as.vector((1/UNIsub-1)/UNIsub)*Vec_psi2)/N
  V17 = (n/N)*colSums(as.vector((1/UNIsub-1)*(n/N)/UNIsub/UNIsub)*Vec_psi2)/N

  V23 = sqrt(n/N)*t(as.vector(1/UNIsub)*psi_sub)%*%(psi_sub)/N
  #V24 = t(as.vector(1/UNIsub)*psi_sub)%*%(Vec_dpsi)/N
  #V25 = sqrt(n/N)*t(as.vector(1/UNIsub)*psi_sub)%*%(Vec_dpsi)/N
  V26 = sqrt(n/N)*t(as.vector(1/UNIsub)*psi_sub)%*%(Vec_psi2)/N
  V27 = sqrt(n/N)*t(as.vector((n/N)/UNIsub/UNIsub)*psi_sub)%*%(Vec_psi2)/N

  #V34 = V25
  #V35 = (n/N)*t(as.vector(1/UNIsub/UNIsub)*psi_sub)%*%(Vec_dpsi)/N
  V36 = (n/N)*t(as.vector(1/UNIsub/UNIsub)*psi_sub)%*%(Vec_psi2)/N
  V37 = (n/N)*t(as.vector((n/N)/UNIsub/UNIsub/UNIsub)*psi_sub)%*%(Vec_psi2)/N

  #V45 = sqrt(n/N)*(t(as.vector(1/UNIsub)*Vec_dpsi)%*%(Vec_dpsi)/N-(colSums(as.vector(1/UNIsub)*Vec_dpsi)/N)%*%t(colSums(as.vector(1/UNIsub)*Vec_dpsi)/N))
  #V46 = sqrt(n/N)*(t(as.vector(1/UNIsub)*Vec_dpsi)%*%(Vec_psi2)/N-(colSums(as.vector(1/UNIsub)*Vec_dpsi)/N)%*%t(colSums(as.vector(1/UNIsub)*Vec_psi2)/N))
  #V47 = sqrt(n/N)*(t(as.vector((n/N)/UNIsub/UNIsub)*Vec_dpsi)%*%(Vec_psi2)/N-(colSums(as.vector(1/UNIsub)*Vec_dpsi)/N)%*%t(colSums(as.vector((n/N)/UNIsub/UNIsub)*Vec_psi2)/N))

  #V56 = (n/N)*(t(as.vector(1/UNIsub/UNIsub)*Vec_dpsi)%*%(Vec_psi2)/N-(colSums(as.vector(1/UNIsub)*Vec_dpsi)/N)%*%t(colSums(as.vector(1/UNIsub)*Vec_psi2)/N))
  #V57 = (n/N)*(t(as.vector((n/N)/UNIsub/UNIsub/UNIsub)*Vec_dpsi)%*%(Vec_psi2)/N-(colSums(as.vector(1/UNIsub)*Vec_dpsi)/N)%*%t(colSums(as.vector((n/N)/UNIsub/UNIsub)*Vec_psi2)/N))

  V67 = (n/N)*(t(as.vector((n/N)/UNIsub/UNIsub/UNIsub)*Vec_psi2)%*%(Vec_psi2)/N-(colSums(as.vector(1/UNIsub)*Vec_psi2)/N)%*%t(colSums(as.vector((n/N)/UNIsub/UNIsub)*Vec_psi2)/N))

  V = rbind(cbind(V22,V23,V26,V27),
            cbind(t(V23),V33,V36,V37),
            cbind(t(V26),t(V36),V66,V67),
            cbind(t(V27),t(V37),t(V67),V77))
  eigen(V)$value
  Decomp_V = eigen(V)
  sel <- Decomp_V$values >=1e-8
  TV <- Decomp_V$vectors[, sel]
  sqrtV <- TV %*% diag(sqrt(Decomp_V$values[sel])) %*% t(TV)

  hOPT = as.vector(Y-1+1/(1+exp(X%*%theta_wht_uni)))*X
  G1 = -t(as.vector(1/UNIsub)*psi_sub)%*%psi_sub/N
  GM = rbind(G1,-G1)
  Omega11 = (n/N)*t(as.vector(1/UNIsub/UNIsub)*psi_sub)%*%psi_sub/N
  mu_hat = colMeans(hOPT)
  Omega12 = -(n/N)*t(as.vector(1/UNIsub)*psi_sub)%*%psi_sub/N - (n/N)*(colSums(as.vector((1/UNIsub-1)/UNIsub)*psi_sub)/N)%*%t(mu_hat)
  Omega22 = (n/N)*t(as.vector(1/UNIsub)*psi_sub)%*%psi_sub/N + (n/N)*(sum(1/UNIsub-1)/N)*mu_hat%*%t(mu_hat)
  OmegaM = rbind(cbind(Omega11,Omega12),
                 cbind(t(Omega12),Omega22))
  AM = ginv(t(GM)%*%ginv(OmegaM)%*%GM)%*%t(GM)%*%ginv(OmegaM)

  psi_dd = matrix(0,dx,dx^2)
  psi_psi_d = matrix(0,dx,dx^2)
  psi_psi_dpi = matrix(0,dx,dx^2)
  for (j in 1:length(Ysub_uni)) {
    psi_dd = psi_dd + (1/UNIsub[j])*kronecker.prod(Xsub_uni[j,]%*%t(Xsub_uni[j,]),as.vector(((exp(Xsub_uni[j,]%*%theta_wht_uni))^3-exp(Xsub_uni[j,]%*%theta_wht_uni))
                                                                                            /((1+exp(Xsub_uni[j,]%*%theta_wht_uni))^4))*t(Xsub_uni[j,]))/N
    psi_psi_d = psi_psi_d + (1/UNIsub[j])*kronecker.prod(Xsub_uni[j,]%*%t(Xsub_uni[j,]),
                                                         as.vector(2*(Ysub_uni[j]-exp(Xsub_uni[j,]%*%theta_wht_uni)/(1+exp(Xsub_uni[j,]%*%theta_wht_uni)))
                                                                   *(-exp(Xsub_uni[j,]%*%theta_wht_uni)/((1+exp(Xsub_uni[j,]%*%theta_wht_uni))^2)))*t(Xsub_uni[j,]))/N
    psi_psi_dpi = psi_psi_dpi + ((n/N)/UNIsub[j]/UNIsub[j])*kronecker.prod(Xsub_uni[j,]%*%t(Xsub_uni[j,]),
                                                                           as.vector(2*(Ysub_uni[j]-exp(Xsub_uni[j,]%*%theta_wht_uni)/(1+exp(Xsub_uni[j,]%*%theta_wht_uni)))
                                                                                     *(-exp(Xsub_uni[j,]%*%theta_wht_uni)/((1+exp(Xsub_uni[j,]%*%theta_wht_uni))^2)))*t(Xsub_uni[j,]))/N

  }

  ns = 1000
  US = t(sqrtV%*%t(MASS::mvrnorm(ns, rep(0, 4*dx + (dx^2-dx)), diag(rep(1,4*dx + (dx^2-dx))))))
  LS_US = matrix(NA,ns,dx)
  for (j in 1:ns) {
    U2 = US[j,1:dx]
    U3 = US[j,(dx+1):(2*dx)]
    U6 = US[j,(2*dx+1):(3*dx + (dx^2-dx)/2)]
    U7 = US[j,(3*dx + (dx^2-dx)/2+1):(4*dx + (dx^2-dx))]
    vec_upper = U6
    mat_rec <- matrix(0, dx, dx)
    mat_rec[upper.tri(mat_rec, diag = TRUE)] <- vec_upper
    mat_rec[lower.tri(mat_rec)] <- t(mat_rec)[lower.tri(mat_rec)]
    mat_U6 = mat_rec
    vec_upper = U7
    mat_rec <- matrix(0, dx, dx)
    mat_rec[upper.tri(mat_rec, diag = TRUE)] <- vec_upper
    mat_rec[lower.tri(mat_rec)] <- t(mat_rec)[lower.tri(mat_rec)]
    mat_U7 = mat_rec

    R_Gu = -(mat_U6/sqrt(n) + psi_psi_d%*%matrix(c(rep(c(-ginv(G1)%*%U3/sqrt(n),rep(rep(0,dx),dx)),dx-1),c(-ginv(G1)%*%U3/sqrt(n))),dx^2,dx))
    R_Gm = -R_Gu
    R_Omega_uu = mat_U7/sqrt(n) + psi_psi_dpi%*%matrix(c(rep(c(-ginv(G1)%*%U3/sqrt(n),rep(rep(0,dx),dx)),dx-1),c(-ginv(G1)%*%U3/sqrt(n))),dx^2,dx)
    R_Omega_um = -(n/N)*R_Omega_uu - ((n/N)*colSums(as.vector(1/UNIsub/UNIsub)*psi_sub)/N)%*%t(U2/sqrt(N) - U3/sqrt(n))
    R_Omega_mu = t(R_Omega_um)
    R_Omega_mm = -(n/N)*R_Omega_uu - ((n/N)*sum(1/UNIsub-1)/N)*(U2/sqrt(N)-U3/sqrt(n))%*%t(U2/sqrt(N)-U3/sqrt(n))

    Bmm = -ginv(Omega22-t(Omega12)%*%ginv(Omega11)%*%Omega12)
    Bum = Bmm%*%t(Omega12)%*%ginv(Omega11)
    Bmu = t(Bum)
    Buu = ginv(Omega11) + ginv(Omega11)%*%Omega12%*%(-Bmu)

    Gu = G1
    Gm = - G1

    R_Bmm = - Bmm%*%(R_Omega_mm - (R_Omega_mu%*%ginv(Omega11)%*%Omega12 +
                                     t(Omega12)%*%ginv(Omega11)%*%(R_Omega_uu)%*%ginv((Omega11))%*%Omega12 +
                                     t(Omega12)%*%ginv(Omega11)%*%R_Omega_um))%*%Bmm
    R_Bum = (R_Bmm%*%t(Omega12)%*%ginv(Omega11) + Bmm%*%R_Omega_mu%*%ginv(Omega11) + Bmm%*%t(Omega12)%*%ginv(Omega11)%*%R_Omega_uu%*%ginv(Omega11))
    R_Bmu = t(R_Bum)
    R_Buu = ginv(Omega11)%*%R_Omega_uu%*%ginv(Omega11) + ginv(Omega11)%*%R_Omega_uu%*%ginv(Omega11)%*%Omega12%*%Bmu +
      ginv(Omega11)%*%R_Omega_um%*%Bmu + ginv(Omega11)%*%Omega12%*%R_Bmu

    R_GM_OmegaM_GM = R_Gu%*%Buu%*%Gu + Gu%*%R_Buu%*%Gu + Gu%*%Buu%*%R_Gu +
      R_Gu%*%Bum%*%Gm + Gu%*%R_Bum%*%Gu + Gu%*%Bum%*%R_Gm +
      R_Gm%*%Bmm%*%Gm + Gm%*%R_Bmm%*%Gm + Gm%*%Bmm%*%R_Gm
    R_GM_OmegaM_GM_inv = ginv(t(GM)%*%ginv(OmegaM)%*%GM)%*%R_GM_OmegaM_GM%*%ginv(t(GM)%*%ginv(OmegaM)%*%GM)
    R_GM_OmegaM = cbind(R_Gu%*%Buu + Gu%*%R_Buu + R_Gm%*%Bmu + Gu%*%R_Bmu, R_Gu%*%Bum + Gu%*%R_Bum + R_Gm%*%Bmm + Gu%*%R_Bmm)
    R_AM = R_GM_OmegaM_GM_inv %*% (t(GM)%*%ginv(OmegaM) + R_GM_OmegaM) + ginv(t(GM)%*%ginv(OmegaM)%*%GM) %*% R_GM_OmegaM
    L1 = R_AM %*% c(U3/sqrt(n),-U2/sqrt(N))
    L2 = R_AM %*% rbind(psi_dd,-psi_dd)%*%kronecker.prod(-ginv(G1)%*%U3/sqrt(n),-ginv(G1)%*%U3/sqrt(n))
    L3 = R_AM %*% rbind(rbind(-mat_U6/sqrt(n),mat_U6/sqrt(n)))%*%(-ginv(G1)%*%U3/sqrt(n))
    L4 = R_AM %*% rbind(rbind(-psi_psi_d,psi_psi_d))%*%kronecker.prod(-ginv(G1)%*%U3/sqrt(n),-ginv(G1)%*%U3/sqrt(n))

    LS_US[j,] = -(min(n,sqrt(N))/sqrt(N))*AM%*%c(sqrt(N/n)*U3,-U2)-
      (min(n,sqrt(N)))*AM%*%rbind(psi_dd/2,-psi_dd/2)%*%kronecker.prod(-ginv(G1)%*%U3/sqrt(n),-ginv(G1)%*%U3/sqrt(n))+
      (min(n,sqrt(N)))*AM%*%rbind(rbind(-mat_U6/sqrt(n),mat_U6/sqrt(n)))%*%(-ginv(G1)%*%U3/sqrt(n))+
      (min(n,sqrt(N)))*AM%*%rbind(rbind(-psi_psi_d,psi_psi_d))%*%kronecker.prod(-ginv(G1)%*%U3/sqrt(n),-ginv(G1)%*%U3/sqrt(n)) -
      (min(n,sqrt(N)))*(L1 -L2 + L3 + L4)
    # -
    #   (min(n,sqrt(N)))*ginv(t(GM)%*%ginv(OmegaM)%*%GM)%*%(1)%*%AM%*%(c(sqrt(N/n)*U3,-U2)/sqrt(N)) -
    #   (min(n,sqrt(N)))*ginv(t(GM)%*%ginv(OmegaM)%*%GM)%*%rbind(rbind(-mat_U6/sqrt(n),mat_U6/sqrt(n)))%*%ginv(OmegaM) -
    #   (min(n,sqrt(N)))*ginv(t(GM)%*%ginv(OmegaM)%*%GM)%*%(matrix(matrix(psi_psi_d,dx^2,dx,byrow = TRUE)%*%(-ginv(G1)%*%U3/sqrt(n)),dx,dx,byrow = TRUE))%*%ginv(OmegaM) -
    #   (min(n,sqrt(N)))*t(GM)%*%ginv(OmegaM)%*%(rbind(cbind(mat_U7/sqrt(n) + matrix(matrix(psi_psi_dpi,dx^2,dx,byrow = TRUE)%*%(-ginv(G1)%*%U3/sqrt(n)),dx,dx,byrow = TRUE),
    #                                                        -(n/N)%*%mat_U6/sqrt(n) - (n/N)%*%matrix(matrix(psi_psi_d,dx^2,dx,byrow = TRUE)%*%(-ginv(G1)%*%U3/sqrt(n)),dx,dx,byrow = TRUE)),
    #                                                  cbind(t(-(n/N)%*%mat_U6/sqrt(n) - (n/N)%*%matrix(matrix(psi_psi_d,dx^2,dx,byrow = TRUE)%*%(-ginv(G1)%*%U3/sqrt(n)),dx,dx,byrow = TRUE)),
    #                                                        (n/N)%*%mat_U6/sqrt(n) + (n/N)%*%matrix(matrix(psi_psi_d,dx^2,dx,byrow = TRUE)%*%(-ginv(G1)%*%U3/sqrt(n)),dx,dx,byrow = TRUE))))%*%ginv(OmegaM)
  }

  mMAS_opth_CIL = theta_mMAS_opth_wht_uni - apply(LS_US,2,function(x)quantile(x,0.975))/min(n,sqrt(N))
  mMAS_opth_CIU = theta_mMAS_opth_wht_uni - apply(LS_US,2,function(x)quantile(x,0.025))/min(n,sqrt(N))
  mMAS_opth_sd = apply(LS_US,2,sd)/min(n,sqrt(N))


  res = list(UNI = theta_wht_uni,
             UNI_sd = UNI_sd,
             UNI_CIL = UNI_CIL,
             UNI_CIU = UNI_CIU,
             rMAS_xy = theta_rMAS_xy_wht_uni,
             rMAS_xy_sd = rMAS_xy_sd,
             rMAS_xy_CIL = rMAS_xy_CIL,
             rMAS_xy_CIU = rMAS_xy_CIU,
             rMAS_opth = theta_rMAS_opth_wht_uni,
             rMAS_opth_sd = rMAS_opth_sd,
             rMAS_opth_CIL = rMAS_opth_CIL,
             rMAS_opth_CIU = rMAS_opth_CIU,
             mMAS_xy = theta_mMAS_xy_wht_uni,
             mMAS_xy_sd = mMAS_xy_sd,
             mMAS_xy_CIL = mMAS_xy_CIL,
             mMAS_xy_CIU = mMAS_xy_CIU,
             mMAS_opth = theta_mMAS_opth_wht_uni,
             mMAS_opth_sd = mMAS_opth_sd,
             mMAS_opth_CIL = mMAS_opth_CIL,
             mMAS_opth_CIU = mMAS_opth_CIU)

  return(res)
}


N = 1000000
nseq = c(0.1)*10000
dx = 31 # include intercept term
rho = 0

theta0 = c(0,rep(0.2,dx-1))

simulation = 100

dim_theta = length(theta0)
Res_UNI = array(NA, c(length(nseq), simulation, dim_theta))
Res_UNI_sd = array(NA, c(length(nseq), simulation, dim_theta))

UNI_bias = array(NA, c(length(nseq), dim_theta))
UNI_sd = array(NA, c(length(nseq), dim_theta))
UNI_rmse = array(NA, c(length(nseq), dim_theta))

Res_UNI_CIL = array(NA, c(length(nseq), simulation, dim_theta))
Res_UNI_CIU = array(NA, c(length(nseq), simulation, dim_theta))

UNI_CP <- matrix(NA, length(nseq), dim_theta)
UNI_esd <- matrix(NA, length(nseq), dim_theta)

Res_rMAS_opth = array(NA, c(length(nseq), simulation, dim_theta))
Res_rMAS_opth_sd = array(NA, c(length(nseq), simulation, dim_theta))

Res_rMAS_xy = array(NA, c(length(nseq), simulation, dim_theta))
Res_rMAS_xy_sd = array(NA, c(length(nseq), simulation, dim_theta))

rMAS_opth_bias = array(NA, c(length(nseq), dim_theta))
rMAS_opth_sd = array(NA, c(length(nseq), dim_theta))
rMAS_opth_rmse = array(NA, c(length(nseq), dim_theta))

Res_rMAS_opth_CIL = array(NA, c(length(nseq), simulation, dim_theta))
Res_rMAS_opth_CIU = array(NA, c(length(nseq), simulation, dim_theta))

rMAS_opth_CP <- matrix(NA, length(nseq), dim_theta)
rMAS_opth_esd <- matrix(NA, length(nseq), dim_theta)

rMAS_xy_bias = array(NA, c(length(nseq), dim_theta))
rMAS_xy_sd = array(NA, c(length(nseq), dim_theta))
rMAS_xy_rmse = array(NA, c(length(nseq), dim_theta))

Res_rMAS_xy_CIL = array(NA, c(length(nseq), simulation, dim_theta))
Res_rMAS_xy_CIU = array(NA, c(length(nseq), simulation, dim_theta))

rMAS_xy_CP <- matrix(NA, length(nseq), dim_theta)
rMAS_xy_esd <- matrix(NA, length(nseq), dim_theta)


Res_mMAS_opth = array(NA, c(length(nseq), simulation, dim_theta))
Res_mMAS_opth_sd = array(NA, c(length(nseq), simulation, dim_theta))

mMAS_opth_bias = array(NA, c(length(nseq), dim_theta))
mMAS_opth_sd = array(NA, c(length(nseq), dim_theta))
mMAS_opth_rmse = array(NA, c(length(nseq), dim_theta))

Res_mMAS_opth_CIL = array(NA, c(length(nseq), simulation, dim_theta))
Res_mMAS_opth_CIU = array(NA, c(length(nseq), simulation, dim_theta))

mMAS_opth_CP <- matrix(NA, length(nseq), dim_theta)
mMAS_opth_esd <- matrix(NA, length(nseq), dim_theta)

mMAS_xy_bias = array(NA, c(length(nseq), dim_theta))
mMAS_xy_sd = array(NA, c(length(nseq), dim_theta))
mMAS_xy_rmse = array(NA, c(length(nseq), dim_theta))

Res_mMAS_xy = array(NA, c(length(nseq), simulation, dim_theta))
Res_mMAS_xy_sd = array(NA, c(length(nseq), simulation, dim_theta))

Res_mMAS_xy_CIL = array(NA, c(length(nseq), simulation, dim_theta))
Res_mMAS_xy_CIU = array(NA, c(length(nseq), simulation, dim_theta))

mMAS_xy_CP <- matrix(NA, length(nseq), dim_theta)
mMAS_xy_esd <- matrix(NA, length(nseq), dim_theta)


for (k in 1:length(nseq)) {
  n = nseq[k]

  cl <<- parallel::makeCluster(50, setup_strategy = "sequential")
  parallel::clusterExport(cl, c("N","n","dx", "rho", "theta0"))
  parallel::clusterEvalQ(cl,c(source("functions.R"),library("fastGHQuad"),library("fastmatrix"),library("expm")))
  Res = parallel::parLapply(cl, 1:simulation, my_fun)
  parallel::stopCluster(cl)

  for (i in 1:simulation) {

    Res_UNI[k,i,] = Res[[i]]$UNI
    Res_UNI_CIL[k,i,] = Res[[i]]$UNI_CIL
    Res_UNI_CIU[k,i,] = Res[[i]]$UNI_CIU
    Res_UNI_sd[k,i,] = Res[[i]]$UNI_sd

    Res_rMAS_opth[k,i,] = Res[[i]]$rMAS_opth
    Res_rMAS_opth_sd[k,i,] = Res[[i]]$rMAS_opth_sd
    Res_rMAS_opth_CIL[k,i,] = Res[[i]]$rMAS_opth_CIL
    Res_rMAS_opth_CIU[k,i,] = Res[[i]]$rMAS_opth_CIU

    Res_rMAS_xy[k,i,] = Res[[i]]$rMAS_xy
    Res_rMAS_xy_sd[k,i,] = Res[[i]]$rMAS_xy_sd
    Res_rMAS_xy_CIL[k,i,] = Res[[i]]$rMAS_xy_CIL
    Res_rMAS_xy_CIU[k,i,] = Res[[i]]$rMAS_xy_CIU

    Res_mMAS_opth[k,i,] = Res[[i]]$mMAS_opth
    Res_mMAS_opth_sd[k,i,] = Res[[i]]$mMAS_opth_sd
    Res_mMAS_opth_CIL[k,i,] = Res[[i]]$mMAS_opth_CIL
    Res_mMAS_opth_CIU[k,i,] = Res[[i]]$mMAS_opth_CIU

    Res_mMAS_xy[k,i,] = Res[[i]]$mMAS_xy
    Res_mMAS_xy_sd[k,i,] = Res[[i]]$mMAS_xy_sd
    Res_mMAS_xy_CIL[k,i,] = Res[[i]]$mMAS_xy_CIL
    Res_mMAS_xy_CIU[k,i,] = Res[[i]]$mMAS_xy_CIU
  }

  UNI_CP[k,] = colMeans((rep(1,simulation)%*%t(theta0)<Res_UNI_CIU[k,,])&(rep(1,simulation)%*%t(theta0)>Res_UNI_CIL[k,,]))
  UNI_esd[k,] = colMeans(Res_UNI_sd[k,,])
  UNI_bias[k,] = colMeans(Res_UNI[k,,])-theta0
  UNI_sd[k,] = sqrt(colMeans((Res_UNI[k,,]-rep(1,simulation)%*%t(colMeans(Res_UNI[k,,])))^2))
  UNI_rmse[k,] = sqrt(colMeans((Res_UNI[k,,]-rep(1,simulation)%*%t(theta0))^2))

  rMAS_opth_CP[k,] = colMeans((rep(1,simulation)%*%t(theta0)<Res_rMAS_opth_CIU[k,,])&(rep(1,simulation)%*%t(theta0)>Res_rMAS_opth_CIL[k,,]))
  rMAS_opth_esd[k,] = colMeans(Res_rMAS_opth_sd[k,,])
  rMAS_opth_bias[k,] = colMeans(Res_rMAS_opth[k,,])-theta0
  rMAS_opth_sd[k,] = sqrt(colMeans((Res_rMAS_opth[k,,]-rep(1,simulation)%*%t(colMeans(Res_rMAS_opth[k,,])))^2))
  rMAS_opth_rmse[k,] = sqrt(colMeans((Res_rMAS_opth[k,,]-rep(1,simulation)%*%t(theta0))^2))

  rMAS_xy_CP[k,] = colMeans((rep(1,simulation)%*%t(theta0)<Res_rMAS_xy_CIU[k,,])&(rep(1,simulation)%*%t(theta0)>Res_rMAS_xy_CIL[k,,]))
  rMAS_xy_esd[k,] = colMeans(Res_rMAS_xy_sd[k,,])
  rMAS_xy_bias[k,] = colMeans(Res_rMAS_xy[k,,])-theta0
  rMAS_xy_sd[k,] = sqrt(colMeans((Res_rMAS_xy[k,,]-rep(1,simulation)%*%t(colMeans(Res_rMAS_xy[k,,])))^2))
  rMAS_xy_rmse[k,] = sqrt(colMeans((Res_rMAS_xy[k,,]-rep(1,simulation)%*%t(theta0))^2))

  mMAS_opth_CP[k,] = colMeans((rep(1,simulation)%*%t(theta0)<Res_mMAS_opth_CIU[k,,])&(rep(1,simulation)%*%t(theta0)>Res_mMAS_opth_CIL[k,,]))
  mMAS_opth_esd[k,] = colMeans(Res_mMAS_opth_sd[k,,])
  mMAS_opth_bias[k,] = colMeans(Res_mMAS_opth[k,,])-theta0
  mMAS_opth_sd[k,] = sqrt(colMeans((Res_mMAS_opth[k,,]-rep(1,simulation)%*%t(colMeans(Res_mMAS_opth[k,,])))^2))
  mMAS_opth_rmse[k,] = sqrt(colMeans((Res_mMAS_opth[k,,]-rep(1,simulation)%*%t(theta0))^2))

  mMAS_xy_CP[k,] = colMeans((rep(1,simulation)%*%t(theta0)<Res_mMAS_xy_CIU[k,,])&(rep(1,simulation)%*%t(theta0)>Res_mMAS_xy_CIL[k,,]))
  mMAS_xy_esd[k,] = colMeans(Res_mMAS_xy_sd[k,,])
  mMAS_xy_bias[k,] = colMeans(Res_mMAS_xy[k,,])-theta0
  mMAS_xy_sd[k,] = sqrt(colMeans((Res_mMAS_xy[k,,]-rep(1,simulation)%*%t(colMeans(Res_mMAS_xy[k,,])))^2))
  mMAS_xy_rmse[k,] = sqrt(colMeans((Res_mMAS_xy[k,,]-rep(1,simulation)%*%t(theta0))^2))

  print("CP of each dimension")
  res_cp = data.frame(UNI=round(UNI_CP[k,],4),
                      rMAS_opth=round(rMAS_opth_CP[k,],4),
                      rMAS_xy=round(rMAS_xy_CP[k,],4),
                      mMAS_opth=round(mMAS_opth_CP[k,],4),
                      mMAS_xy=round(mMAS_xy_CP[k,],4))
  print(res_cp)


  print("Bias of each dimension")
  res_bias = data.frame(UNI=round(UNI_bias[k,],4),
                        rMAS_opth=round(rMAS_opth_bias[k,],4),
                        rMAS_xy=round(rMAS_xy_bias[k,],4),
                        mMAS_opth=round(mMAS_opth_bias[k,],4),
                        mMAS_xy=round(mMAS_xy_bias[k,],4))
  print(res_bias)

  print("SD of each dimension")
  res_sd_esd = data.frame(UNI_sd=round(UNI_sd[k,],4),
                          UNI_esd=round(UNI_esd[k,],4),
                          rMAS_opth_sd=round(rMAS_opth_sd[k,],4),
                          rMAS_opth_esd=round(rMAS_opth_esd[k,],4),
                          rMAS_xy_sd=round(rMAS_xy_sd[k,],4),
                          rMAS_xy_esd=round(rMAS_xy_esd[k,],4),
                          mMAS_opth_sd=round(mMAS_opth_sd[k,],4),
                          mMAS_opth_esd=round(mMAS_opth_esd[k,],4),
                          mMAS_xy_sd=round(mMAS_xy_sd[k,],4),
                          mMAS_xy_esd=round(mMAS_xy_esd[k,],4))
  print(res_sd_esd)


}

time_ignore = proc.time()-tmp

print(time_ignore)

#save.image(file = "MAS.RData")
