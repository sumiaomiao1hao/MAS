library(MASS)

getMLE_whole_Weibull <- function(x, y, start){
  Qf <- function(para){
    para_alpha = para[1]
    para_beta = para[-1]
    val = -sum((1/N)*(log(para_alpha)+(para_alpha-1)*log(y)
                      +x%*%para_beta-y^(para_alpha)*exp(x%*%para_beta)))
    return(val)
  }
  res = nlminb(start,Qf, lower = c(0,rep(-Inf,length(start)-1)))$par
  return(res)
}

getMLE_wht_Weibull <- function(xsub, ysub, pisub, start){
  Qf <- function(para){
    para_alpha = para[1]
    para_beta = para[-1]
    val = -sum((1/(N*pisub))*(log(para_alpha)+(para_alpha-1)*log(ysub)
                              +xsub%*%para_beta-ysub^(para_alpha)*exp(xsub%*%para_beta)))
    return(val)
  }
  res = nlminb(start,Qf, lower = c(0,rep(-Inf,length(start)-1)))$par
  return(res)
}


getGMM_mMAS_opth_wht_Weibull <- function(xsub, x, ysub, y, pisub, para_init){
  para_plt = para_init
  para_alpha = para_init[1]
  para_beta = para_init[-1] 
  EG = -digamma(1) # digamma
  # Theorem 3.5 in [Newey,1994]
  plt_alpha = para_plt[1]
  plt_beta = para_plt[-1]
  
  psi_alpha_sub = as.vector((1/plt_alpha+log(ysub)-((ysub^plt_alpha)*log(ysub))*exp(xsub%*%plt_beta)))
  psi_beta_sub = as.vector((1-(ysub^(plt_alpha))*exp(xsub%*%plt_beta)))*xsub
  psi_sub = cbind(psi_alpha_sub,psi_beta_sub)
    
  psi_alpha = as.vector(1/plt_alpha+log(y)-((y^plt_alpha)*log(y))*exp(x%*%plt_beta))
  psi_beta = as.vector((1-(y^(plt_alpha))*exp(x%*%plt_beta)))*x
  psi = cbind(psi_alpha,psi_beta)
  
  mu = rep(1,length(ysub)) %*% t(as.vector(colMeans(psi)))
  
  
  ET = exp(-(plt_alpha/para_alpha)*xsub%*%para_beta+xsub%*%plt_beta)
  GPG = gamma(1+plt_alpha/para_alpha)*digamma(1+plt_alpha/para_alpha)
  Xbeta = xsub%*%para_beta
  
  a_alpha_sub = 1/plt_alpha-(EG/para_alpha)-Xbeta/para_alpha-(GPG/para_alpha-gamma(1+plt_alpha/para_alpha)*Xbeta/para_alpha)*ET
  a_beta_sub = as.vector(1-gamma(1+plt_alpha/para_alpha)*ET)*xsub
  a_sub= cbind(a_alpha_sub,a_beta_sub)

  g1_alpha = as.vector((1/pisub)*(1/para_alpha+log(ysub)-((ysub^para_alpha)*log(ysub))*exp(Xbeta)))
  g1_beta = as.vector((1/pisub)*(1-(ysub^(para_alpha))*exp(Xbeta)))*xsub
  g2 = (1/pisub)*(a_sub - mu)
  g = cbind(g1_alpha,g1_beta,g2)
  
  
  d <- dim(g)[2]-dim(g2)[2]
  p = dim(g2)[2]
  D = (sum((1/pisub))/N)*rbind(matrix(0,d,p),diag(rep(-1,p)))
  phi = psi_sub - mu
  Dphi <- phi%*%t(D)
  
  s2 <- (n/N)*(t(g+Dphi)%*%(g+Dphi) + t((1 / pisub - 1) * Dphi) %*% Dphi)/N  #+ diag(rep(1,dim(g)[2]))*(1e-14)#+ (n/N)*(t((1/pisub)*g)%*%phi/N)%*%t(D)+(n/N)*D%*%t((1/pisub)*phi)%*%g/N + (n/N)*(D%*%t((1/pisub)*phi))%*%(phi%*%t(D))/N
  
  W = ginv(s2)
  
  ghat = colSums(g)/N
  
  A11 = sum(as.vector((1/pisub)*(-1/(para_alpha^2)-exp(Xbeta)
                                 *(ysub^(para_alpha))*((log(ysub))^2))))/N
  A12 = colSums(as.vector(-(1/pisub)*(ysub^(para_alpha))*log(ysub)*exp(Xbeta))*xsub)/N
  A13 = A12
  A14 = (t(as.vector((1/pisub)*((-ysub^(para_alpha))*exp(Xbeta)))*xsub)%*%xsub)/N
  A1 = rbind(c(A11,A12),cbind(A13,A14))
  
  galpha = -(GPG/para_alpha^2+(plt_alpha/para_alpha^3)*GPG*digamma(1+plt_alpha/para_alpha)+(plt_alpha/para_alpha^3)*gamma(1+plt_alpha/para_alpha)*trigamma(1+plt_alpha/para_alpha))

  A21 = sum(as.vector((1/pisub)*(EG/para_alpha^2+Xbeta/para_alpha^2-(galpha+gamma(1+plt_alpha/para_alpha)*Xbeta/para_alpha^2+
                                                                       GPG*plt_alpha*Xbeta/para_alpha^3)*ET-
                                   (GPG/para_alpha-gamma(1+plt_alpha/para_alpha)*Xbeta/para_alpha)*ET*((plt_alpha/para_alpha^2)*Xbeta))))/N
  A22 = colSums(as.vector((1/pisub)*((-1/para_alpha)-(-gamma(1+plt_alpha/para_alpha)/para_alpha
                                                      +(GPG/para_alpha-gamma(1+plt_alpha/para_alpha)*Xbeta/para_alpha)*(-plt_alpha/para_alpha))*ET))*xsub)/N
  A23 = colSums(as.vector((1/pisub)*(((plt_alpha/para_alpha^2)*GPG-gamma(1+plt_alpha/para_alpha)*(plt_alpha*Xbeta/para_alpha^2))*ET))*xsub)/N
  A24 = (t(as.vector((1/pisub)*(gamma(1+plt_alpha/para_alpha)*ET*(plt_alpha/para_alpha)))*xsub)%*%xsub)/N
  A2 = rbind(c(A21,A22),cbind(A23,A24))
  
  B = rbind(A1, A2)
  # [Newey,1994,p2150]
  J = t(B)%*%W%*%ghat
  H = ginv(t(B)%*%W%*%B)
  
  res = para_init-H%*%J #+solve(A1)%*%colSums(g2)/N#
  
  
  return(res)
}


getGMM_mMAS_xy_wht_Weibull <- function(xsub, x, ysub, y, pisub, para_init){
  # Theorem 3.5 in [Newey,1994]
  para_alpha = para_init[1]
  para_beta = para_init[-1]
  g1_alpha = as.vector((1/pisub)*(1/para_alpha+log(ysub)-((ysub^para_alpha)*log(ysub))*exp(xsub%*%para_beta)))
  g1_beta = as.vector((1/pisub)*(1-(ysub^(para_alpha))*exp(xsub%*%para_beta)))*xsub
  mu = rep(1,length(ysub)) %*% t(as.vector(colMeans(as.vector(y)*x)))
  g2 = (1/pisub)*(as.vector(gamma(1+1/para_alpha)*exp(-xsub%*%(para_beta/para_alpha)))*xsub - mu)
  g = cbind(g1_alpha,g1_beta,g2)
  
  
  d <- dim(g)[2]-dim(g2)[2]
  p = dim(g2)[2]
  D = (sum((1/pisub))/N)*rbind(matrix(0,d,p),diag(rep(-1,p)))
  phi = as.vector(ysub)*xsub - mu
  Dphi <- phi%*%t(D)
  
  s2 <- (n/N)*(t(g+Dphi)%*%(g+Dphi) + t((1 / pisub - 1) * Dphi) %*% Dphi)/N  #+ diag(rep(1,dim(g)[2]))*(1e-14)#+ (n/N)*(t((1/pisub)*g)%*%phi/N)%*%t(D)+(n/N)*D%*%t((1/pisub)*phi)%*%g/N + (n/N)*(D%*%t((1/pisub)*phi))%*%(phi%*%t(D))/N
  
  W = ginv(s2)
  
  ghat = colSums(g)/N
  
  A11 = sum(as.vector((1/pisub)*(-1/(para_alpha^2)-exp(xsub%*%para_beta)
                                 *(ysub^(para_alpha))*((log(ysub))^2))))/N
  A12 = colSums(as.vector(-(1/pisub)*(ysub^(para_alpha))*log(ysub)*exp(xsub%*%para_beta))*xsub)/N
  A13 = A12
  A14 = (t(as.vector((1/pisub)*((-ysub^(para_alpha))*exp(xsub%*%para_beta)))*xsub)%*%xsub)/N
  A1 = rbind(c(A11,A12),cbind(A13,A14))
  
  A21 = colSums(as.vector((1/pisub)*gamma(1+1/para_alpha)*(-digamma(1+1/para_alpha)+xsub%*%para_beta)
                          *(para_alpha^(-2))*exp(-xsub%*%(para_beta/para_alpha)))*xsub)/N
  A22 = (t(as.vector((1/pisub)*gamma(1+1/para_alpha)*exp(-xsub%*%(para_beta/para_alpha))*(-1/para_alpha))*xsub)%*%xsub)/N
  A2 = cbind(A21,t(A22))
  
  B = rbind(A1, A2)
  # [Newey,1994,p2150]
  J = t(B)%*%W%*%ghat
  H = ginv(t(B)%*%W%*%B)
  
  res = para_init-H%*%J 
  
  
  return(res)
}


getGMM_rMAS_opth_wht_Weibull <- function(xsub, x, ysub, y, pisub, para_init){
  para_plt = para_init
  para_alpha = para_init[1]
  para_beta = para_init[-1] 
  EG = -digamma(1) # digamma
  # Theorem 3.5 in [Newey,1994]
  plt_alpha = para_plt[1]
  plt_beta = para_plt[-1]
  
  psi_alpha_sub = as.vector((1/plt_alpha+log(ysub)-((ysub^plt_alpha)*log(ysub))*exp(xsub%*%plt_beta)))
  psi_beta_sub = as.vector((1-(ysub^(plt_alpha))*exp(xsub%*%plt_beta)))*xsub
  psi_sub = cbind(psi_alpha_sub,psi_beta_sub)
  
  psi_alpha = as.vector(1/plt_alpha+log(y)-((y^plt_alpha)*log(y))*exp(x%*%plt_beta))
  psi_beta = as.vector((1-(y^(plt_alpha))*exp(x%*%plt_beta)))*x
  psi = cbind(psi_alpha,psi_beta)
  r_uni = length(ysub)
  hxy = psi
  dh = dim(hxy)[2]
  mu_hat = colMeans(hxy)
  
  ET = exp(-(plt_alpha/para_alpha)*xsub%*%para_beta+xsub%*%plt_beta)
  GPG = gamma(1+plt_alpha/para_alpha)*digamma(1+plt_alpha/para_alpha)
  Xbeta = xsub%*%para_beta
  
  g1_alpha = as.vector((1/para_alpha+log(ysub)-((ysub^para_alpha)*log(ysub))*exp(Xbeta)))
  g1_beta = as.vector((1-(ysub^(para_alpha))*exp(Xbeta)))*xsub
  psi_sub = cbind(g1_alpha,g1_beta)
  hxy_sub = psi_sub
  phi_sub = hxy_sub - matrix(rep(mu_hat,r_uni),r_uni,dh,byrow = T)
  g = cbind(psi_sub,phi_sub)
  
  U_tilde = colSums((1/(N*pisub))*g)
  
  A11 = sum(as.vector((1/pisub)*(-1/(para_alpha^2)-exp(Xbeta)
                                 *(ysub^(para_alpha))*((log(ysub))^2))))/N
  A12 = colSums(as.vector(-(1/pisub)*(ysub^(para_alpha))*log(ysub)*exp(Xbeta))*xsub)/N
  A13 = A12
  A14 = (t(as.vector((1/pisub)*((-ysub^(para_alpha))*exp(Xbeta)))*xsub)%*%xsub)/N
  G1_tilde  = rbind(c(A11,A12),cbind(A13,A14))
  
  G2_tilde = matrix(0,dh,dx+1)
  G_tilde = rbind(G1_tilde, G2_tilde)
  # [Newey,1994,p2150]
  
  Omega11_tilde = (n/N/N)*t(as.vector(1/pisub/pisub)*psi_sub)%*%(psi_sub)
  Omega12_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*psi_sub)%*%phi_sub
  Omega22_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*phi_sub)%*%phi_sub
  Omega_tilde = rbind(cbind(Omega11_tilde,Omega12_tilde),cbind(t(Omega12_tilde),Omega22_tilde))
  
  # J = t(G_tilde)%*%solve(Omega_tilde)%*%U_tilde
  res = para_init - solve(-G1_tilde)%*%Omega12_tilde%*%solve(Omega22_tilde)%*%(colSums((1/pisub)*phi_sub)/N)
  
  return(res)
}


getGMM_rMAS_xy_wht_Weibull <- function(xsub, x, ysub, y, pisub, para_init){
  # Theorem 3.5 in [Newey,1994]
  para_alpha = para_init[1]
  para_beta = para_init[-1]
  g1_alpha = as.vector((1/pisub)*(1/para_alpha+log(ysub)-((ysub^para_alpha)*log(ysub))*exp(xsub%*%para_beta)))
  g1_beta = as.vector((1/pisub)*(1-(ysub^(para_alpha))*exp(xsub%*%para_beta)))*xsub
  mu = rep(1,length(ysub)) %*% t(as.vector(colMeans(as.vector(y)*x)))
  g2 = (1/pisub)*(as.vector(gamma(1+1/para_alpha)*exp(-xsub%*%(para_beta/para_alpha)))*xsub - mu)
  g = cbind(g1_alpha,g1_beta,g2)
  
  
  d <- dim(g)[2]-dim(g2)[2]
  p = dim(g2)[2]
  D = (sum((1/pisub))/N)*rbind(matrix(0,d,p),diag(rep(-1,p)))
  phi = as.vector(ysub)*xsub - mu
  Dphi <- phi%*%t(D)
  
  s2 <- (n/N)*(t(g+Dphi)%*%(g+Dphi) + t((1 / pisub - 1) * Dphi) %*% Dphi)/N  #+ diag(rep(1,dim(g)[2]))*(1e-14)#+ (n/N)*(t((1/pisub)*g)%*%phi/N)%*%t(D)+(n/N)*D%*%t((1/pisub)*phi)%*%g/N + (n/N)*(D%*%t((1/pisub)*phi))%*%(phi%*%t(D))/N
  
  W = ginv(s2)
  
  ghat = colSums(g)/N
  
  A11 = sum(as.vector((1/pisub)*(-1/(para_alpha^2)-exp(xsub%*%para_beta)
                                 *(ysub^(para_alpha))*((log(ysub))^2))))/N
  A12 = colSums(as.vector(-(1/pisub)*(ysub^(para_alpha))*log(ysub)*exp(xsub%*%para_beta))*xsub)/N
  A13 = A12
  A14 = (t(as.vector((1/pisub)*((-ysub^(para_alpha))*exp(xsub%*%para_beta)))*xsub)%*%xsub)/N
  A1 = rbind(c(A11,A12),cbind(A13,A14))
  
  A21 = colSums(as.vector((1/pisub)*gamma(1+1/para_alpha)*(-digamma(1+1/para_alpha)+xsub%*%para_beta)
                          *(para_alpha^(-2))*exp(-xsub%*%(para_beta/para_alpha)))*xsub)/N
  A22 = (t(as.vector((1/pisub)*gamma(1+1/para_alpha)*exp(-xsub%*%(para_beta/para_alpha))*(-1/para_alpha))*xsub)%*%xsub)/N
  A2 = cbind(A21,t(A22))
  
  B = rbind(A1, A2)
  # [Newey,1994,p2150]
  J = t(B)%*%W%*%ghat
  H = ginv(t(B)%*%W%*%B)
  
  res = para_init-H%*%J 
  
  
  return(res)
}
