library(MASS)
getMLE_whole_Logit <- function(x, y, start){
  df = data.frame(y = y, X = x[,-1])
  glm(y ~ .,
      family = binomial(link = "logit"),
      data = df)$coefficients
}
#################### Subsampled MLE ##############################

getMLE_wht_Logit <- function(xsub, ysub, pisub, start){
  df = data.frame(y = ysub, X = xsub[,-1])
  glm(y ~ .,family = binomial(link = "logit"),
      data = df,
      weights = 1/(N*pisub))$coefficients
}
# ===================== Coreset in [Munteanu,NIPS,2018] =====================
# install.packages("Matrix") # if not already installed
library(Matrix)

# Exact：DwX = QR 

coreset_exact_qr <- function(M, w, m, y = NULL) {
  ns <- nrow(M); ds <- ncol(M)
  if (length(w) != ns) stop("length(w) must equal nrow(M)")
  
  # DwX = QR，where D = diag(w)
  # Dhalf <- w
  # DwX <- Dhalf * X  
  qr_res <- qr(M)#qr(DwX)
  Q <- qr.Q(qr_res)  # n x r（r<=d）
  # ：||Q_i||_2
  qnorm2 <- sqrt(rowSums(Q^2))
  
  # s_i = ||Q_i||_2 + w_i / W
  W <- sum(w)
  s_raw <- qnorm2 + w / W
  
  S <- sum(s_raw)
  p <- s_raw / S
  
  idx <- sample(1:ns, m, replace = TRUE, prob = p)#.weighted_reservoir(s_round, k)
  
  p_out <- p[idx]
  
  list(idx = idx, p_out = p_out)
}


#################### MAS ##############################

getGMM_mMAS_opth_wht_Logit <- function(xsub, x, ysub, y, pisub, id, para_plt){
  # Theorem 3.5 in [Newey,1994]
  r_uni = length(ysub)
  mu_hat = t(y-1+1/(1+exp(x%*%para_plt)))%*%x/length(y)
  dh = dim(xsub)[2]
  psi_sub = as.vector(ysub-1+1/(1+exp(xsub%*%para_plt)))*xsub
  phi_sub = - matrix(rep(mu_hat,r_uni),r_uni,dh,byrow = T)
  
  
  U1_tilde = colSums((1/(N*pisub))*psi_sub)
  U2_tilde = sum(1/(N*pisub))*(-mu_hat)
  U_tilde = c(U1_tilde,U2_tilde)
  
  A1 = -(t(as.vector((1/pisub)*(exp(xsub%*%para_plt)/((1+exp(xsub%*%para_plt))^2)))*xsub)%*%xsub)/N
  G_tilde = rbind(A1, -A1)
  # [Newey,1994,p2150]
  
  hmu = psi_sub - matrix(rep(mu_hat,r_uni),r_uni,dh,byrow = T)
  Omega11_tilde = (n/N/N)*t(as.vector(1/pisub/pisub)*psi_sub)%*%(psi_sub)
  Omega12_tilde = (n/N/N)*t(as.vector(1/pisub)*psi_sub)%*%((1/pisub)*phi_sub-hmu)
  Omega22_tilde = (n/N/N)*t(as.vector(1/pisub/pisub)*phi_sub)%*%phi_sub-
    (n/N/N)*t(as.vector(1/pisub)*phi_sub)%*%hmu-
    (n/N/N)*t(as.vector(1/pisub)*hmu)%*%phi_sub+
    (n/N/N)*t(as.vector(1/pisub)*hmu)%*%hmu
  Omega_tilde = rbind(cbind(Omega11_tilde,Omega12_tilde),cbind(t(Omega12_tilde),Omega22_tilde))
  
  J = t(G_tilde)%*%ginv(Omega_tilde)%*%U_tilde
  res = para_plt-t(ginv(t(G_tilde)%*%ginv(Omega_tilde)%*%G_tilde)%*%J)
  
  #print(proc.time()-tmp)
  return(as.vector(res))
}

getGMM_mMAS_xy_wht_Logit <- function(xsub, x, ysub, y, pisub, id, para_plt){
  # Theorem 3.5 in [Newey,1994]
  tmp = proc.time()
  r_uni = length(ysub)
  mu_hat = t(y)%*%x/length(y)
  proc.time() - tmp
  hxy_sub = as.vector(ysub)*(xsub)
  ax = as.vector(exp(xsub%*%para_plt)/(1+exp(xsub%*%para_plt)))*xsub  # hxy
  psi_sub = as.vector(ysub-exp(xsub%*%para_plt)/(1+exp(xsub%*%para_plt)))*xsub
  proc.time() - tmp
  phi_sub = ax - matrix(rep(mu_hat,r_uni),r_uni,dx,byrow = T)
  g = cbind(psi_sub,phi_sub)
  U_tilde = colSums((1/(N*pisub))*g)
  
  A1 = -(t(as.vector((1/pisub)*(exp(xsub%*%para_plt)/((1+exp(xsub%*%para_plt))^2)))*xsub)%*%xsub)/N
  G_tilde = rbind(A1, -A1)
  # [Newey,1994,p2150]
  
  hmu = hxy_sub - matrix(rep(mu_hat,r_uni),r_uni,dx,byrow = T)
  Omega11_tilde = (n/N/N)*t(as.vector(1/pisub/pisub)*psi_sub)%*%(psi_sub)
  Omega12_tilde = (n/N/N)*t(as.vector(1/pisub)*psi_sub)%*%((1/pisub)*phi_sub-hmu)
  Omega22_tilde = (n/N/N)*t(as.vector(1/pisub/pisub)*phi_sub)%*%phi_sub-
    (n/N/N)*t(as.vector(1/pisub)*phi_sub)%*%hmu-
    (n/N/N)*t(as.vector(1/pisub)*hmu)%*%phi_sub+
    (n/N/N)*t(as.vector(1/pisub)*hmu)%*%hmu
  Omega_tilde = rbind(cbind(Omega11_tilde,Omega12_tilde),cbind(t(Omega12_tilde),Omega22_tilde))
  
  J = t(G_tilde)%*%ginv(Omega_tilde)%*%U_tilde
  res = para_plt-t(ginv(t(G_tilde)%*%ginv(Omega_tilde)%*%G_tilde)%*%J)
  proc.time() - tmp
  
  return(as.vector(res))
}


getGMM_rMAS_opth_wht_Logit <- function(xsub, x, ysub, y, pisub, id, para_plt){
  # Theorem 3.5 in [Newey,1994]
  tmp = proc.time()
  r_uni = length(ysub)
  mu_hat = t(y-1+1/(1+exp(x%*%para_plt)))%*%x/length(y)
  psi_sub = as.vector(ysub-1+1/(1+exp(xsub%*%para_plt)))*xsub
  phi_sub = psi_sub - matrix(rep(mu_hat,r_uni),r_uni,dx,byrow = T)
  
  G1_tilde = -(t(as.vector((1/pisub)*(exp(xsub%*%para_plt)/((1+exp(xsub%*%para_plt))^2)))*xsub)%*%xsub)/N
  
  Omega12_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*psi_sub)%*%phi_sub
  Omega22_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*phi_sub)%*%phi_sub
  
  # J = t(G_tilde)%*%ginv(Omega_tilde)%*%U_tilde
  res = para_plt - ginv(-G1_tilde)%*%Omega12_tilde%*%ginv(Omega22_tilde)%*%as.vector(-mu_hat)
  proc.time() - tmp
  return(as.vector(res))
}


getGMM_rMAS_xy_wht_Logit <- function(xsub, x, ysub, y, pisub, id, para_plt){
  # Theorem 3.5 in [Newey,1994]
  tmp = proc.time()
  r_uni = length(ysub)
  mu_hat = t(y)%*%x/length(y)
  psi_sub = as.vector(ysub-exp(xsub%*%para_plt)/(1+exp(xsub%*%para_plt)))*xsub
  hxy_sub = as.vector(ysub)*(xsub)
  phi_sub = hxy_sub - matrix(rep(mu_hat,r_uni),r_uni,dx,byrow = T)
  g = cbind(psi_sub,phi_sub)
  
  U_tilde = colSums((1/(N*pisub))*g)
  
  G1_tilde = -(t(as.vector((1/pisub)*(exp(xsub%*%para_plt)/((1+exp(xsub%*%para_plt))^2)))*xsub)%*%xsub)/N
  # [Newey,1994,p2150]
  
  Omega12_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*psi_sub)%*%phi_sub
  Omega22_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*phi_sub)%*%phi_sub
  
  # J = t(G_tilde)%*%ginv(Omega_tilde)%*%U_tilde
  res = para_plt - ginv(-G1_tilde)%*%Omega12_tilde%*%ginv(Omega22_tilde)%*%(colSums((1/pisub)*phi_sub)/N)
  
  proc.time() - tmp
  return(as.vector(res))
}
