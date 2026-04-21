
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
load("AirData_cc.RData")
source("functions.R")

tinit = proc.time()

Y_initial <- AirData_cc[,1]
Y <- as.numeric(Y_initial>15)
N <- length(Y)
X_initial <- AirData_cc[,-1]

X1_trans <- as.numeric((X_initial[,1]>700)&(X_initial[,1]<1800)) # binary: if departure time is between 7am and 6pm
X2_trans <- as.numeric((X_initial[,3]>=1)&(X_initial[,3]<=5))# binary: 1 if departure occurred during the weekend
X3_trans <- as.numeric(X_initial[,4]>15) # binary: 1 if departure delay >15 minutes or more.
X <- cbind(rep(1,N),X1_trans,X2_trans,X3_trans,X1_trans*X2_trans,X1_trans*X3_trans,X2_trans*X3_trans)

rm(AirData_cc,Y_initial,X_initial,X1_trans,X2_trans,X3_trans)
gc()

dx <- dim(X)[2]

n <- c(5)*10000
n0 <- 2000

tinit = proc.time()

set.seed(17)

start_theta = rep(0,dx)

###### Pilot sample ############
tmp = proc.time()

uni_0 = rep(n0/N,N)
I_0 <- rbinom(1:N, 1, uni_0)
id_0 = as.logical(I_0)
Xsub_0 <- X[id_0,]
Ysub_0 <- Y[id_0]
UNIsub_0 = uni_0[id_0]

time_sample_uni0 = proc.time()-tmp

rm(uni_0,id_0)
gc()

tmp = proc.time()
theta_init = getMLE_wht_Logit(Xsub_0, Ysub_0, UNIsub_0, start_theta)
time_est_uni0 = proc.time()-tmp

gc()
############## Sampling Probability: UNI ################
tmp = proc.time()

uni = rep(n/N,N)
I <- rbinom(1:N, 1, uni)
id_uni = as.logical(I)
Xsub_uni <- X[id_uni,]
Ysub_uni <- Y[id_uni]
UNIsub = uni[id_uni]
time_sample_uni = proc.time()-tmp

rm(uni,I,id_uni)
gc()
################## Sampling Probability: SOPT ################################
tmp = proc.time()

G_1 = as.matrix(t(as.vector(exp(Xsub_0%*%theta_init)/((1+exp(Xsub_0%*%theta_init))^2))*Xsub_0)%*%Xsub_0, dx, dx)/n0
psi_0 = as.vector(Ysub_0-exp(Xsub_0%*%theta_init)/(1+exp(Xsub_0%*%theta_init)))*Xsub_0
hs_0 = ginv(G_1)%*%t(psi_0)

ls_0 = sqrt(colSums(hs_0^2))
ls_0[ls_0>1e3] = 1e3
c_s = uniroot(function(c) mean(as.numeric(ls_0>c)+c^(-1)*ls_0*as.numeric(ls_0<c))-n/N, c(10^(-100),5000000000),tol =10^(-30))$root

psi = as.vector(Y-exp(X%*%theta_init)/(1+exp(X%*%theta_init)))*X
hs = ginv(G_1)%*%t(psi)
ls = sqrt(colSums(hs^2))
ls[ls>1e3] = 1e3
sopt = as.numeric(ls>c_s)+c_s^(-1)*ls*as.numeric(ls<=c_s)

R_s <- rbinom(1:N, 1, sopt)
id_s = as.logical(R_s)
Xsub_sopt <- X[id_s,]
Ysub_sopt <- Y[id_s]
SOPTsub = sopt[id_s]

time_sample_sopt = proc.time()-tmp

rm(G_1,psi_0,hs_0,ls_0,psi,hs,ls,sopt,R_s,id_s)
gc()
# #########################
tmp = proc.time()
theta_wht_uni = getMLE_wht_Logit(Xsub_uni, Ysub_uni, UNIsub, start_theta)
time_wht_est_uni = proc.time()-tmp

tmp = proc.time()
theta_wht_sopt = getMLE_wht_Logit(Xsub_sopt, Ysub_sopt, SOPTsub, start_theta)
time_wht_est_sopt = proc.time()-tmp

tmp = proc.time()
theta_mMAS_opth_wht_uni = getGMM_mMAS_opth_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, theta_wht_uni)
time_mMAS_opth_wht_est_uni = proc.time()-tmp

tmp = proc.time()
theta_mMAS_xy_wht_uni = getGMM_mMAS_xy_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, theta_wht_uni)
time_mMAS_xy_wht_est_uni = proc.time()-tmp

tmp = proc.time()
theta_mMAS_opth_wht_sopt = getGMM_mMAS_opth_wht_Logit(Xsub_sopt, X, Ysub_sopt, Y, SOPTsub, theta_wht_sopt)
time_mMAS_opth_wht_est_sopt = proc.time()-tmp

tmp = proc.time()
theta_mMAS_xy_wht_sopt = getGMM_mMAS_xy_wht_Logit(Xsub_sopt, X, Ysub_sopt, Y, SOPTsub, theta_wht_sopt)
time_mMAS_xy_wht_est_sopt = proc.time()-tmp


tmp = proc.time()
theta_rMAS_opth_wht_uni = getGMM_rMAS_opth_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, theta_wht_uni)
time_rMAS_opth_wht_est_uni = proc.time()-tmp

tmp = proc.time()
theta_rMAS_xy_wht_uni = getGMM_rMAS_xy_wht_Logit(Xsub_uni, X, Ysub_uni, Y, UNIsub, theta_wht_uni)
time_rMAS_xy_wht_est_uni = proc.time()-tmp

tmp = proc.time()
theta_rMAS_opth_wht_sopt = getGMM_rMAS_opth_wht_Logit(Xsub_sopt, X, Ysub_sopt, Y, SOPTsub, theta_wht_sopt)
time_rMAS_opth_wht_est_sopt = proc.time()-tmp

tmp = proc.time()
theta_rMAS_xy_wht_sopt = getGMM_rMAS_xy_wht_Logit(Xsub_sopt, X, Ysub_sopt, Y, SOPTsub, theta_wht_sopt)
time_rMAS_xy_wht_est_sopt = proc.time()-tmp


time_uni = time_sample_uni[[3]] + time_wht_est_uni[[3]]
time_wht_sopt = time_sample_uni0[[3]]+time_est_uni0[[3]]+time_sample_sopt[[3]]+time_wht_est_sopt[[3]]
time_mMAS_opth_uni = time_sample_uni0[[3]]+time_est_uni0[[3]] + time_sample_uni[[3]] + time_wht_est_uni[[3]] + time_mMAS_opth_wht_est_uni[[3]]
time_mMAS_xy_uni = time_sample_uni0[[3]]+time_est_uni0[[3]] + time_sample_uni[[3]] + time_wht_est_uni[[3]] + time_mMAS_xy_wht_est_uni[[3]]
time_mMAS_opth_wht_sopt = time_sample_uni0[[3]]+time_est_uni0[[3]] + time_sample_sopt[[3]] + time_wht_est_sopt[[3]] + time_mMAS_opth_wht_est_sopt[[3]]
time_mMAS_xy_wht_sopt = time_sample_uni0[[3]]+time_est_uni0[[3]] + time_sample_sopt[[3]] + time_wht_est_sopt[[3]] + time_mMAS_xy_wht_est_sopt[[3]]
time_rMAS_opth_uni = time_sample_uni0[[3]]+time_est_uni0[[3]] + time_sample_uni[[3]] + time_wht_est_uni[[3]] + time_rMAS_opth_wht_est_uni[[3]]
time_rMAS_xy_uni = time_sample_uni0[[3]]+time_est_uni0[[3]] + time_sample_uni[[3]] + time_wht_est_uni[[3]] + time_rMAS_xy_wht_est_uni[[3]]
time_rMAS_opth_wht_sopt = time_sample_uni0[[3]]+time_est_uni0[[3]] + time_sample_sopt[[3]] + time_wht_est_sopt[[3]] + time_rMAS_opth_wht_est_sopt[[3]]
time_rMAS_xy_wht_sopt = time_sample_uni0[[3]]+time_est_uni0[[3]] + time_sample_sopt[[3]] + time_wht_est_sopt[[3]] + time_rMAS_xy_wht_est_sopt[[3]]

######### esd

g1 <- as.vector((1/UNIsub)*(Ysub_uni-exp(Xsub_uni%*%theta_wht_uni)/(1+exp(Xsub_uni%*%theta_wht_uni))))*Xsub_uni
Omega_11_uni <- (n/N)*t(g1)%*%g1/N #+ diag(rep(1,dim(g1)[2]))*(1e-14)
W_11 <- ginv(Omega_11_uni)
A <- (t(as.vector((1/UNIsub)*(exp(Xsub_uni%*%theta_wht_uni)/((1+exp(Xsub_uni%*%theta_wht_uni))^2)))*Xsub_uni)%*%Xsub_uni)/N
G_1 <- -A
V_wht_uni <- (n^{-1})*ginv(t(G_1)%*%W_11%*%G_1)
esd_wht_uni <- sqrt(diag(V_wht_uni))

g1 <- as.vector((1/SOPTsub)*(Ysub_sopt-exp(Xsub_sopt%*%theta_wht_sopt)/(1+exp(Xsub_sopt%*%theta_wht_sopt))))*Xsub_sopt
Omega_11_sopt <- (n/N)*t(g1)%*%g1/N #+ diag(rep(1,dim(g1)[2]))*(1e-14)
W_11 <- ginv(Omega_11_sopt)
G_1 <- -(t(as.vector((1/SOPTsub)*(exp(Xsub_sopt%*%theta_wht_sopt)/((1+exp(Xsub_sopt%*%theta_wht_sopt))^2)))*Xsub_sopt)%*%Xsub_sopt)/N
V_s_sopt <- (n^{-1})*ginv(t(G_1)%*%W_11%*%G_1)
esd_wht_sopt <- sqrt(diag(V_s_sopt))

mu = rep(1,length(Ysub_uni)) %*% t(as.vector(colMeans(as.vector(Y)*X)))
psi_sub = as.vector(Ysub_uni)*Xsub_uni
a_sub = as.vector(exp(Xsub_uni%*%theta_mMAS_xy_wht_uni)/(1+exp(Xsub_uni%*%theta_mMAS_xy_wht_uni)))*Xsub_uni  # hxy
g1 = as.vector((1/UNIsub)*(Ysub_uni-exp(Xsub_uni%*%theta_mMAS_xy_wht_uni)/(1+exp(Xsub_uni%*%theta_mMAS_xy_wht_uni))))*Xsub_uni
g2 = (1/UNIsub)*(a_sub - mu)
g = cbind(g1,g2)
d <- dim(g1)[2]
p = dim(g2)[2]
D = rbind(matrix(0,d,p),diag(rep(-1,p)))
phi = psi_sub - mu
Dphi <- phi%*%t(D)
Omega_uni <- (n/N)*(t(g+Dphi)%*%(g+Dphi) + t((1 / UNIsub - 1) * Dphi) %*% Dphi)/N#+ diag(rep(1,dim(g)[2]))*(1e-14) #+ (n/N)*(t((1/UNIsub)*g)%*%phi/N)%*%t(D)+(n/N)*D%*%t((1/UNIsub)*phi)%*%g/N + (n/N)*(D%*%t((1/UNIsub)*phi))%*%(phi%*%t(D))/N
W <- ginv(Omega_uni)
A1 = -(t(as.vector((1/UNIsub)*(exp(Xsub_uni%*%theta_mMAS_xy_wht_uni)/((1+exp(Xsub_uni%*%theta_mMAS_xy_wht_uni))^2)))*Xsub_uni)%*%Xsub_uni)/N
A2 = (t(as.vector((1/UNIsub)*(exp(Xsub_uni%*%theta_mMAS_xy_wht_uni)/((1+exp(Xsub_uni%*%theta_mMAS_xy_wht_uni))^2)))*Xsub_uni)%*%Xsub_uni)/N
G = rbind(A1, t(A2))
V_as_star_uni <- (n^{-1})*ginv(t(G)%*%W%*%G)
esd_mMAS_xy_wht_uni <- sqrt(diag(V_as_star_uni))

mu = rep(1,length(Ysub_uni)) %*% t(as.vector(colMeans(as.vector(Y-exp(X%*%theta_init)/(1+exp(X%*%theta_init)))*X)))
psi_sub = as.vector(Ysub_uni-exp(Xsub_uni%*%theta_init)/(1+exp(Xsub_uni%*%theta_init)))*Xsub_uni
a_sub = as.vector(exp(Xsub_uni%*%theta_mMAS_opth_wht_uni)/(1+exp(Xsub_uni%*%theta_mMAS_opth_wht_uni))-exp(Xsub_uni%*%theta_init)/(1+exp(Xsub_uni%*%theta_init)))*Xsub_uni # hxy
g1 <- as.vector((1/UNIsub)*(Ysub_uni-exp(Xsub_uni%*%theta_mMAS_opth_wht_uni)/(1+exp(Xsub_uni%*%theta_mMAS_opth_wht_uni))))*Xsub_uni
g2 <- (1/UNIsub)*(a_sub-mu)
g <- cbind(g1,g2)
d <- dim(g1)[2]
p = dim(g2)[2]
D = rbind(matrix(0,d,p),diag(rep(-1,p)))
phi = psi_sub-mu
Dphi <- phi%*%t(D)
Omega_uni <- (n/N)*(t(g+Dphi)%*%(g+Dphi) + t((1 / UNIsub - 1) * Dphi) %*% Dphi)/N #+ diag(rep(1,dim(g)[2]))*(1e-14)
W <- ginv(Omega_uni)
A1 = -(t(as.vector((1/UNIsub)*(exp(Xsub_uni%*%theta_mMAS_opth_wht_uni)/((1+exp(Xsub_uni%*%theta_mMAS_opth_wht_uni))^2)))*Xsub_uni)%*%Xsub_uni)/N
A2 = (t(as.vector((1/UNIsub)*(exp(Xsub_uni%*%theta_mMAS_opth_wht_uni)/((1+exp(Xsub_uni%*%theta_mMAS_opth_wht_uni))^2)))*Xsub_uni)%*%Xsub_uni)/N
G = rbind(A1, A2)
V_as_star_uni <- (n^{-1})*ginv(t(G)%*%W%*%G)
esd_mMAS_opth_wht_uni <- sqrt(diag(V_as_star_uni))


mu = rep(1,length(Ysub_sopt)) %*% t(as.vector(colMeans(as.vector(Y)*X)))
psi_sub = as.vector(Ysub_sopt)*Xsub_sopt
a_sub = as.vector(exp(Xsub_sopt%*%theta_mMAS_xy_wht_sopt)/(1+exp(Xsub_sopt%*%theta_mMAS_xy_wht_sopt)))*Xsub_sopt  # hxy
g1 = as.vector((1/SOPTsub)*(Ysub_sopt-exp(Xsub_sopt%*%theta_mMAS_xy_wht_sopt)/(1+exp(Xsub_sopt%*%theta_mMAS_xy_wht_sopt))))*Xsub_sopt
g2 = (1/SOPTsub)*(a_sub - mu)
g = cbind(g1,g2)
d <- dim(g1)[2]
p = dim(g2)[2]
D = rbind(matrix(0,d,p),diag(rep(-1,p)))
phi = psi_sub - mu
Dphi <- phi%*%t(D)
Omega_sopt <- (n/N)*(t(g+Dphi)%*%(g+Dphi) + t((1 / SOPTsub - 1) * Dphi) %*% Dphi)/N#+ diag(rep(1,dim(g)[2]))*(1e-14) #+ (n/N)*(t((1/SOPTsub)*g)%*%phi/N)%*%t(D)+(n/N)*D%*%t((1/SOPTsub)*phi)%*%g/N + (n/N)*(D%*%t((1/SOPTsub)*phi))%*%(phi%*%t(D))/N
W <- ginv(Omega_sopt)
A1 = -(t(as.vector((1/SOPTsub)*(exp(Xsub_sopt%*%theta_mMAS_xy_wht_sopt)/((1+exp(Xsub_sopt%*%theta_mMAS_xy_wht_sopt))^2)))*Xsub_sopt)%*%Xsub_sopt)/N
A2 = (t(as.vector((1/SOPTsub)*(exp(Xsub_sopt%*%theta_mMAS_xy_wht_sopt)/((1+exp(Xsub_sopt%*%theta_mMAS_xy_wht_sopt))^2)))*Xsub_sopt)%*%Xsub_sopt)/N
G = rbind(A1, t(A2))
V_as_star_sopt <- (n^{-1})*ginv(t(G)%*%W%*%G)
esd_mMAS_xy_wht_sopt <- sqrt(diag(V_as_star_sopt))

mu = rep(1,length(Ysub_sopt)) %*% t(as.vector(colMeans(as.vector(Y-exp(X%*%theta_init)/(1+exp(X%*%theta_init)))*X)))
psi_sub = as.vector(Ysub_sopt-exp(Xsub_sopt%*%theta_init)/(1+exp(Xsub_sopt%*%theta_init)))*Xsub_sopt
a_sub = as.vector(exp(Xsub_sopt%*%theta_mMAS_opth_wht_sopt)/(1+exp(Xsub_sopt%*%theta_mMAS_opth_wht_sopt))-exp(Xsub_sopt%*%theta_init)/(1+exp(Xsub_sopt%*%theta_init)))*Xsub_sopt # hxy
g1 <- as.vector((1/SOPTsub)*(Ysub_sopt-exp(Xsub_sopt%*%theta_mMAS_opth_wht_sopt)/(1+exp(Xsub_sopt%*%theta_mMAS_opth_wht_sopt))))*Xsub_sopt
g2 <- (1/SOPTsub)*(a_sub-mu)
g <- cbind(g1,g2)
d <- dim(g1)[2]
p = dim(g2)[2]
D = rbind(matrix(0,d,p),diag(rep(-1,p)))
phi = psi_sub-mu
Dphi <- phi%*%t(D)
Omega_sopt <- (n/N)*(t(g+Dphi)%*%(g+Dphi) + t((1 / SOPTsub - 1) * Dphi) %*% Dphi)/N #+ diag(rep(1,dim(g)[2]))*(1e-14)
W <- ginv(Omega_sopt)
A1 = -(t(as.vector((1/SOPTsub)*(exp(Xsub_sopt%*%theta_mMAS_opth_wht_sopt)/((1+exp(Xsub_sopt%*%theta_mMAS_opth_wht_sopt))^2)))*Xsub_sopt)%*%Xsub_sopt)/N
A2 = (t(as.vector((1/SOPTsub)*(exp(Xsub_sopt%*%theta_mMAS_opth_wht_sopt)/((1+exp(Xsub_sopt%*%theta_mMAS_opth_wht_sopt))^2)))*Xsub_sopt)%*%Xsub_sopt)/N
G = rbind(A1, A2)
V_as_star_sopt <- (n^{-1})*ginv(t(G)%*%W%*%G)
esd_mMAS_opth_wht_sopt <- sqrt(diag(V_as_star_sopt))

### rMAS
psi_sub = as.vector(Ysub_uni-exp(Xsub_uni%*%theta_init)/(1+exp(Xsub_uni%*%theta_init)))*Xsub_uni
hxy =  as.vector(Y-1+1/(1+exp(X%*%theta_wht_uni)))*X
dh = dim(hxy)[2]
r = length(Ysub_uni)
mu_hat = colMeans(hxy)
hxy_uni = as.vector(Ysub_uni-1+1/(1+exp(Xsub_uni%*%theta_wht_uni)))*Xsub_uni
phi_sub = hxy_uni - matrix(rep(mu_hat,r),r,dh,byrow = T)
G1_tilde = -(t(as.vector((1/UNIsub)*(exp(Xsub_uni%*%theta_mMAS_opth_wht_uni)/((1+exp(Xsub_uni%*%theta_mMAS_opth_wht_uni))^2)))*Xsub_uni)%*%Xsub_uni)/N
G2_tilde = matrix(0,dh,dx)
G = rbind(G1_tilde, G2_tilde)
Omega11_tilde = (n/N/N)*t(as.vector(1/UNIsub/UNIsub)*psi_sub)%*%(psi_sub)
Omega12_tilde = (n/N/N)*t(as.vector((1/UNIsub)*(1/UNIsub-1))*psi_sub)%*%phi_sub
Omega22_tilde = (n/N/N)*t(as.vector((1/UNIsub)*(1/UNIsub-1))*phi_sub)%*%phi_sub
Omega_tilde = rbind(cbind(Omega11_tilde,Omega12_tilde),cbind(t(Omega12_tilde),Omega22_tilde))
W <- ginv(Omega_tilde)
V_as_star_uni <- (n^{-1})*ginv(t(G)%*%W%*%G)
esd_rMAS_opth_wht_uni <- sqrt(diag(V_as_star_uni))

psi_sub = as.vector(Ysub_sopt-exp(Xsub_sopt%*%theta_init)/(1+exp(Xsub_sopt%*%theta_init)))*Xsub_sopt
hxy =  as.vector(Y-1+1/(1+exp(X%*%theta_wht_sopt)))*X
dh = dim(hxy)[2]
r = length(Ysub_sopt)
mu_hat = colMeans(hxy)
hxy_sopt = as.vector(Ysub_sopt-1+1/(1+exp(Xsub_sopt%*%theta_wht_sopt)))*Xsub_sopt
phi_sub = hxy_sopt - matrix(rep(mu_hat,r),r,dh,byrow = T)
G1_tilde = -(t(as.vector((1/SOPTsub)*(exp(Xsub_sopt%*%theta_mMAS_opth_wht_sopt)/((1+exp(Xsub_sopt%*%theta_mMAS_opth_wht_sopt))^2)))*Xsub_sopt)%*%Xsub_sopt)/N
G2_tilde = matrix(0,dh,dx)
G = rbind(G1_tilde, G2_tilde)
Omega11_tilde = (n/N/N)*t(as.vector(1/SOPTsub/SOPTsub)*psi_sub)%*%(psi_sub)
Omega12_tilde = (n/N/N)*t(as.vector((1/SOPTsub)*(1/SOPTsub-1))*psi_sub)%*%phi_sub
Omega22_tilde = (n/N/N)*t(as.vector((1/SOPTsub)*(1/SOPTsub-1))*phi_sub)%*%phi_sub
Omega_tilde = rbind(cbind(Omega11_tilde,Omega12_tilde),cbind(t(Omega12_tilde),Omega22_tilde))
W <- ginv(Omega_tilde)
V_as_star_sopt <- (n^{-1})*ginv(t(G)%*%W%*%G)
esd_rMAS_opth_wht_sopt <- sqrt(diag(V_as_star_sopt))

psi_sub = as.vector(Ysub_uni-exp(Xsub_uni%*%theta_init)/(1+exp(Xsub_uni%*%theta_init)))*Xsub_uni
hxy =  as.vector(Y)*X
dh = dim(hxy)[2]
r = length(Ysub_uni)
mu_hat = colMeans(hxy)
hxy_uni = as.vector(Ysub_uni)*Xsub_uni
phi_sub = hxy_uni - matrix(rep(mu_hat,r),r,dh,byrow = T)
G1_tilde = -(t(as.vector((1/UNIsub)*(exp(Xsub_uni%*%theta_mMAS_xy_wht_uni)/((1+exp(Xsub_uni%*%theta_mMAS_xy_wht_uni))^2)))*Xsub_uni)%*%Xsub_uni)/N
G2_tilde = matrix(0,dh,dx)
G = rbind(G1_tilde, G2_tilde)
Omega11_tilde = (n/N/N)*t(as.vector(1/UNIsub/UNIsub)*psi_sub)%*%(psi_sub)
Omega12_tilde = (n/N/N)*t(as.vector((1/UNIsub)*(1/UNIsub-1))*psi_sub)%*%phi_sub
Omega22_tilde = (n/N/N)*t(as.vector((1/UNIsub)*(1/UNIsub-1))*phi_sub)%*%phi_sub
Omega_tilde = rbind(cbind(Omega11_tilde,Omega12_tilde),cbind(t(Omega12_tilde),Omega22_tilde))
W <- ginv(Omega_tilde)
V_as_star_uni <- (n^{-1})*ginv(t(G)%*%W%*%G)
esd_rMAS_xy_wht_uni <- sqrt(diag(V_as_star_uni))

psi_sub = as.vector(Ysub_sopt-exp(Xsub_sopt%*%theta_init)/(1+exp(Xsub_sopt%*%theta_init)))*Xsub_sopt
hxy =  as.vector(Y)*X
dh = dim(hxy)[2]
r = length(Ysub_sopt)
mu_hat = colMeans(hxy)
hxy_sopt = as.vector(Ysub_sopt)*Xsub_sopt
phi_sub = hxy_sopt - matrix(rep(mu_hat,r),r,dh,byrow = T)
G1_tilde = -(t(as.vector((1/SOPTsub)*(exp(Xsub_sopt%*%theta_mMAS_xy_wht_sopt)/((1+exp(Xsub_sopt%*%theta_mMAS_xy_wht_sopt))^2)))*Xsub_sopt)%*%Xsub_sopt)/N
G2_tilde = matrix(0,dh,dx)
G = rbind(G1_tilde, G2_tilde)
Omega11_tilde = (n/N/N)*t(as.vector(1/SOPTsub/SOPTsub)*psi_sub)%*%(psi_sub)
Omega12_tilde = (n/N/N)*t(as.vector((1/SOPTsub)*(1/SOPTsub-1))*psi_sub)%*%phi_sub
Omega22_tilde = (n/N/N)*t(as.vector((1/SOPTsub)*(1/SOPTsub-1))*phi_sub)%*%phi_sub
Omega_tilde = rbind(cbind(Omega11_tilde,Omega12_tilde),cbind(t(Omega12_tilde),Omega22_tilde))
W <- ginv(Omega_tilde)
V_as_star_sopt <- (n^{-1})*ginv(t(G)%*%W%*%G)
esd_rMAS_xy_wht_sopt <- sqrt(diag(V_as_star_sopt))

res = data.frame(esd_wht_uni= esd_wht_uni,
                 esd_rMAS_xy_wht_uni = esd_rMAS_xy_wht_uni,
                 esd_rMAS_opth_wht_uni = esd_rMAS_opth_wht_uni,
                 esd_mMAS_xy_wht_uni = esd_mMAS_xy_wht_uni,
                 esd_mMAS_opth_wht_uni = esd_mMAS_opth_wht_uni,
                 esd_wht_sopt= esd_wht_sopt,
                 esd_rMAS_xy_wht_sopt = esd_rMAS_xy_wht_sopt,
                 esd_rMAS_opth_wht_sopt = esd_rMAS_opth_wht_sopt,
                 esd_mMAS_xy_wht_sopt = esd_mMAS_xy_wht_sopt,
                 esd_mMAS_opth_wht_sopt = esd_mMAS_opth_wht_sopt)
save(res, file = "res_esd.RData")
print(round(res,3))
time_ignore = proc.time()-tinit

print(time_ignore)

