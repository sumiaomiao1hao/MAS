library(MASS)

getMLE_whole_Logit <- function(x, y, start){
  ni = dim(y)[2]
  rule10  <- gaussHermiteData(10)
  Qf <- function(para){
    para1 = para[-1]
    para2 = para[1]
    z1 = c()
    for (j in 1:ni) {
      z1[j] = sum((1/N)*(as.vector(y[,j])*(x[,,j]%*%para1)))
    }
    val1 = sum(z1)
    
    val2 = c()
    for(i in 1:N){
      xi = x[i,,]
      yi = y[i,]
      f <- function(u){
        z2 = 0
        for(j in 1:ni){
          z2 = z2 + (sqrt(2)*para2*yi[j]*u-log(1+exp(as.vector(para1%*%xi[,j])+sqrt(2)*para2*u)))
        }
        return(exp(z2)/(sqrt(pi)))
      }
      val2[i] = ghQuad(f,rule10)
    }
    
    val = -(val1 + sum((1/N)*(log(val2))))
    
    return(val)
  }
  res = nlminb(start,Qf,lower = c(0,rep(-Inf,dx)))$par
  return(res)
}


getMLE_wht_Logit <- function(xsub, ysub, pisub, start){
  ni = dim(ysub)[2]
  r_uni = dim(ysub)[1]
  rule10  <- gaussHermiteData(10)
  Qf <- function(para){
    para1 = para[-1]
    para2 = para[1]
    z1 = c()
    for (j in 1:ni) {
      z1[j] = sum((1/(N*pisub))*(ysub[,j]*(xsub[,,j]%*%para1)))
    }
    val1 = sum(z1)
    
    val2 = c()
    for(i in 1:r_uni){
      x = xsub[i,,]
      y = ysub[i,]
      f <- function(u){
        z2 = 0
        for(j in 1:ni){
          z2 = z2 + (sqrt(2)*para2*y[j]*u-log(1+exp(as.vector(para1%*%x[,j])+sqrt(2)*para2*u)))
        }
        return(exp(z2)/(sqrt(pi)))
      }
      val2[i] = ghQuad(f,rule10)
    }
    
    val = -(val1 + sum((1/(N*pisub))*(log(val2))))
    
    return(val)
  }
  res = nlminb(start,Qf,lower = c(0,rep(-Inf,dx)))$par
  return(res)
}


getGMM_mMAS_apph_wht_Logit <- function(xsub, xall, ysub, yall, pisub, id, xi, para_init){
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
  ax_beta_sub = ax_part2 - ax_part1
  
  ax = cbind(ax1_sigma_sub,ax_beta_sub)
  
  phi_sub_1 = ax[,1] - rep(mu_hat[1],r_uni)
  phi_sub_2 = ax[,-1] - matrix(rep(mu_hat[-1],r_uni),r_uni,dh-1,byrow = T)
  phi_sub = cbind(phi_sub_1,phi_sub_2)
  
  U1_tilde = c(psi_sigma,psi_beta)
  U2_tilde = colSums((1/pisub)*phi_sub)/N
  U_tilde = c(U1_tilde,U2_tilde)
  
  G1_tilde = -t((1/pisub)*psi_sub)%*%psi_sub/N#rbind(cbind(G1_11_tilde,t(G1_12_tilde)),cbind(G1_12_tilde,G1_22_tilde))
  G2_tilde = t((1/pisub)*hxy_uni)%*%psi_sub/N
  
  G_tilde = rbind(G1_tilde, G2_tilde)
  
  hmu = hxy_uni - matrix(rep(mu_hat,r_uni),r_uni,dh,byrow = T)
  Omega11_tilde = (n/N/N)*t(as.vector(1/pisub/pisub)*psi_sub)%*%(psi_sub)
  Omega12_tilde = (n/N/N)*t(as.vector(1/pisub)*psi_sub)%*%((1/pisub)*phi_sub-hmu)
  Omega22_tilde = (n/N/N)*t(as.vector(1/pisub/pisub)*phi_sub)%*%phi_sub-
    (n/N/N)*t(as.vector(1/pisub)*phi_sub)%*%hmu-
    (n/N/N)*t(as.vector(1/pisub)*hmu)%*%phi_sub+
    (n/N/N)*t(as.vector(1/pisub)*hmu)%*%hmu
  Omega_tilde = rbind(cbind(Omega11_tilde,Omega12_tilde),cbind(t(Omega12_tilde),Omega22_tilde))
  
  J = t(G_tilde)%*%ginv(Omega_tilde)%*%U_tilde
  res = para_init-t(ginv(t(G_tilde)%*%ginv(Omega_tilde)%*%G_tilde)%*%J)
  #res = para_init - ginv(-G1_tilde)%*%Omega12_tilde%*%ginv(Omega22_tilde)%*%(colSums((1/pisub)*hxy_uni)/N-mu_hat)
  
  return(res)
}


getGMM_mMAS_xy_wht_Logit <- function(xsub, xall, ysub, yall, pisub, id, para_init){
  # Theorem 3.5 in [Newey,1994]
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
  
  G_tilde = rbind(G1_tilde, G2_tilde)
  
  hmu = hxy_uni - matrix(rep(mu_hat,r_uni),r_uni,dh,byrow = T)
  Omega11_tilde = (n/N/N)*t(as.vector(1/pisub/pisub)*psi_sub)%*%(psi_sub)
  Omega12_tilde = (n/N/N)*t(as.vector(1/pisub)*psi_sub)%*%((1/pisub)*phi_sub-hmu)
  Omega22_tilde = (n/N/N)*t(as.vector(1/pisub/pisub)*phi_sub)%*%phi_sub-
    (n/N/N)*t(as.vector(1/pisub)*phi_sub)%*%hmu-
    (n/N/N)*t(as.vector(1/pisub)*hmu)%*%phi_sub+
    (n/N/N)*t(as.vector(1/pisub)*hmu)%*%hmu
  Omega_tilde = rbind(cbind(Omega11_tilde,Omega12_tilde),cbind(t(Omega12_tilde),Omega22_tilde))
  
  J = t(G_tilde)%*%ginv(Omega_tilde)%*%U_tilde
  res = para_init-t(ginv(t(G_tilde)%*%ginv(Omega_tilde)%*%G_tilde)%*%J)
  
  return(res)
}


getGMM_rMAS_apph_wht_Logit <- function(xsub, xall, ysub, yall, pisub, id, xi, para_init){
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
  Omega12_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*psi_sub)%*%phi_sub
  Omega22_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*phi_sub)%*%phi_sub
  
  res = para_init - ginv(-G1_tilde)%*%Omega12_tilde%*%ginv(Omega22_tilde)%*%(colSums((1/pisub)*phi_sub)/N)
  return(res)
}

getGMM_rMAS_xy_wht_Logit <- function(xsub, xall, ysub, yall, pisub, id, para_init){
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
  Omega12_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*psi_sub)%*%phi_sub
  Omega22_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*phi_sub)%*%phi_sub
  
  res = para_init - ginv(-G1_tilde)%*%Omega12_tilde%*%ginv(Omega22_tilde)%*%(colSums((1/pisub)*phi_sub)/N)
  
  return(res)
}
