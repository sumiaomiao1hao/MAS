library(MASS)

getMLE_whole_Logit <- function(x, y, start){
  Qf <- function(para){
    val = -sum((1/N)*(y*(x%*%para)-log(1+exp(x%*%para))))
    return(val)
  }
  res = nlminb(start,Qf)$par
  return(res)
}


getMLE_wht_Logit <- function(xsub, ysub, pisub, start){
  Qf <- function(para){
    val = -sum((1/(N*pisub))*(ysub*(xsub%*%para)-log(1+exp(xsub%*%para))))
    return(val)
  }
  res = nlminb(start,Qf)$par
  return(as.vector(res))
}

getGMM_mMAS_opth_wht_Logit <- function(xsub, x, ysub, y, pisub, para_plt){
  # Theorem 3.5 in [Newey,1994]
  r_uni = length(ysub)
  hxy = as.vector(y-1+1/(1+exp(x%*%para_plt)))*x
  dh = dim(hxy)[2]
  mu_hat = colMeans(hxy)
  hxy_sub = as.vector(ysub-1+1/(1+exp(xsub%*%para_plt)))*xsub
  psi_sub = hxy_sub
  ax = as.vector(exp(xsub%*%para_plt)/(1+exp(xsub%*%para_plt))-exp(xsub%*%para_plt)/(1+exp(xsub%*%para_plt)))*xsub # hxy
  phi_sub = ax - matrix(rep(mu_hat,r_uni),r_uni,dh,byrow = T)
  g = cbind(psi_sub,phi_sub)
  
  
  U1_tilde = colSums((1/(N*pisub))*psi_sub)
  U2_tilde = colSums((1/(N*pisub))*phi_sub)
  U_tilde = c(U1_tilde,U2_tilde)
  
  A1 = -(t(as.vector((1/pisub)*(exp(xsub%*%para_plt)/((1+exp(xsub%*%para_plt))^2)))*xsub)%*%xsub)/N
  A2 = (t(as.vector((1/pisub)*(exp(xsub%*%para_plt)/((1+exp(xsub%*%para_plt))^2)))*xsub)%*%xsub)/N
  G_tilde = rbind(A1, A2)
  # [Newey,1994,p2150]
  
  hmu = hxy_sub - matrix(rep(mu_hat,r_uni),r_uni,dh,byrow = T)
  Omega11_tilde = (n/N/N)*t(as.vector(1/pisub/pisub)*psi_sub)%*%(psi_sub)
  Omega12_tilde = (n/N/N)*t(as.vector(1/pisub)*psi_sub)%*%((1/pisub)*phi_sub-hmu)
  Omega22_tilde = (n/N/N)*t(as.vector(1/pisub/pisub)*phi_sub)%*%phi_sub-
    (n/N/N)*t(as.vector(1/pisub)*phi_sub)%*%hmu-
    (n/N/N)*t(as.vector(1/pisub)*hmu)%*%phi_sub+
    (n/N/N)*t(as.vector(1/pisub)*hmu)%*%hmu
  Omega_tilde = rbind(cbind(Omega11_tilde,Omega12_tilde),cbind(t(Omega12_tilde),Omega22_tilde))
  
  J = t(G_tilde)%*%ginv(Omega_tilde)%*%U_tilde
  res = para_plt-t(ginv(t(G_tilde)%*%ginv(Omega_tilde)%*%G_tilde)%*%J)
  
  return(as.vector(res))
}

getGMM_mMAS_xy_wht_Logit <- function(xsub, x, ysub, y, pisub, para_plt){
  # Theorem 3.5 in [Newey,1994]
  r_uni = length(ysub)
  hxy = as.vector(y)*(x)
  dh = dim(hxy)[2]
  mu_hat = colMeans(hxy)
  psi_sub = as.vector(ysub-exp(xsub%*%para_plt)/(1+exp(xsub%*%para_plt)))*xsub
  ax = as.vector(exp(xsub%*%para_plt)/(1+exp(xsub%*%para_plt)))*(xsub)  # hxy
  phi_sub = ax - matrix(rep(mu_hat,r_uni),r_uni,dh,byrow = T)
  g = cbind(psi_sub,phi_sub)
  hxy_sub = as.vector(ysub)*(xsub)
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
  
  J = t(G_tilde)%*%ginv(Omega_tilde)%*%U_tilde
  res = para_plt-t(ginv(t(G_tilde)%*%ginv(Omega_tilde)%*%G_tilde)%*%J)
  
  return(as.vector(res))
}


getGMM_rMAS_opth_wht_Logit <- function(xsub, x, ysub, y, pisub, para_plt){
  # Theorem 3.5 in [Newey,1994]
  
  r_uni = length(ysub)
  hxy = as.vector(y-1+1/(1+exp(x%*%para_plt)))*x
  mu_hat = colMeans(hxy)
  hxy_sub = as.vector(ysub-1+1/(1+exp(xsub%*%para_plt)))*xsub
  psi_sub = hxy_sub 
  phi_sub = hxy_sub - matrix(rep(mu_hat,r_uni),r_uni,dx,byrow = T)
  
  G1_tilde = -(t(as.vector((1/pisub)*(exp(xsub%*%para_plt)/((1+exp(xsub%*%para_plt))^2)))*xsub)%*%xsub)/N
  
  Omega12_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*psi_sub)%*%phi_sub
  Omega22_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*phi_sub)%*%phi_sub
  
  # J = t(G_tilde)%*%ginv(Omega_tilde)%*%U_tilde
  res = para_plt - ginv(-G1_tilde)%*%Omega12_tilde%*%ginv(Omega22_tilde)%*%(-mu_hat)
  
  return(as.vector(res))
}


getGMM_rMAS_xy_wht_Logit <- function(xsub, x, ysub, y, pisub, para_plt){
  # Theorem 3.5 in [Newey,1994]
  r_uni = length(ysub)
  hxy = as.vector(y)*(x)
  dh = dim(hxy)[2]
  mu_hat = colMeans(hxy)
  psi_sub = as.vector(ysub-exp(xsub%*%para_plt)/(1+exp(xsub%*%para_plt)))*xsub
  hxy_sub = as.vector(ysub)*(xsub)
  phi_sub = hxy_sub - matrix(rep(mu_hat,r_uni),r_uni,dh,byrow = T)
  g = cbind(psi_sub,phi_sub)
  
  U_tilde = colSums((1/(N*pisub))*g)
  
  G1_tilde = -(t(as.vector((1/pisub)*(exp(xsub%*%para_plt)/((1+exp(xsub%*%para_plt))^2)))*xsub)%*%xsub)/N
  G2_tilde = matrix(0,dh,dx)
  G_tilde = rbind(G1_tilde, G2_tilde)
  # [Newey,1994,p2150]
  
  Omega12_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*psi_sub)%*%phi_sub
  Omega22_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*phi_sub)%*%phi_sub
  
  # J = t(G_tilde)%*%ginv(Omega_tilde)%*%U_tilde
  res = para_plt - ginv(-G1_tilde)%*%Omega12_tilde%*%ginv(Omega22_tilde)%*%(colSums((1/pisub)*phi_sub)/N)
  
  return(as.vector(res))
}
