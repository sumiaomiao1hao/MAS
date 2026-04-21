rm(list = ls())

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
library(data.table)
source("Functions.R")

library(DIRECT)
library(fastGHQuad)

load("./CrashData.RData")
load("./theta_whole.RData")
###############

tmp = proc.time()
dx = 11
N = Data$N
YX = Data$YX

set.seed(1)
theta_whole = Res_whole$theta
start_theta = c(runif(2,0,1),rnorm(dx,0,1))

# tmp = proc.time()
# theta_whole = getMLE_whole_Logit(YX, start_theta)
# time_whole = proc.time()-tmp
# Res_whole <- list(theta = theta_whole,
#                   time = time_whole)
# save(Res_whole, file = "theta_whole.RData")

n = 10000
n0 = 1000
theta0 <- theta_whole

tinit = proc.time()

############## Sampling Probability: UNI ################
tmp = proc.time()

size_num <- 1:N
uni_0 = rep(n0/N,N)
I_0 <- rbinom(1:N, 1, uni_0)
id_0_ind = as.logical(I_0)
id_0 = size_num[id_0_ind]
YXsub_0 <- lapply(id_0, function(i){YX[[i]]})
UNI_0 = uni_0[id_0]
time_sample_uni = proc.time()-tmp

tmp = proc.time()

size_num <- 1:N
uni = rep(n/N,N)
I <- rbinom(1:N, 1, uni)
id_uni_ind = as.logical(I)
id_uni = size_num[id_uni_ind]
YXsub_uni <- lapply(id_uni, function(i){YX[[i]]})
UNIsub = uni[id_uni]
time_sample_uni = proc.time()-tmp

tmp = proc.time()
theta_wht_uni = getMLE_wht_Logit(YXsub_uni, UNIsub, start_theta)
time_wht_est_uni = proc.time()-tmp

time_wht_uni = time_sample_uni  + time_wht_est_uni

# Res_uni <- list(theta = theta_wht_uni,
#                 time = time_wht_uni)
# save(Res_uni, file = "theta_uni.RData")


################## OPT Approximated h ##############

tmp = proc.time()
yxsub = YXsub_0
pisub = UNI_0
para_init = theta_wht_uni
para1 = para_init[1]
para2 = para_init[2]
para3 = para_init[-(1:2)]

dx = 11
rule10 = gaussHermiteData(10)
gh <- function(fun){
  a = fun(rule10$x[1]) * rule10$w[1]
  for (j in 2:10) {
    a = a + fun(rule10$x[j]) * rule10$w[j]
  }
  return(a)
}

cluster_i <- function(zi){
  if(length(unlist(zi))==(dx+1)){
    ni = 1
  }
  if(length(unlist(zi))>(dx+1)){
    ni = length(zi)
  }

  if(ni==1){
    g1t <- function(s){
      if(length(zi[[1]])<=(dx+1)){
        zij = t(zi)
        yij = zij[,1]
        xij = zij[,-1]
        xij = t(xij)
      }
      if(length(zi[[1]])>(dx+1)){
        zij = zi[[1]]
        yij = zij[,1]
        xij = zij[,-1]
      }

      nij = length(yij)
      f <- function(t){
        if(nij == 1){
          z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
        }
        if(nij > 1){
          z2 = 0
          for (k in 1:nij) {
            z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
        }
        return(exp(z2)/sqrt(pi))
      }
      Inti = ghQuad(f,rule10)

      return(Inti)
    }
    g2t <- function(s){
      if(length(zi[[1]])<=(dx+1)){
        zij = t(zi)
        yij = zij[,1]
        xij = zij[,-1]
        xij = t(xij)
      }
      if(length(zi[[1]])>(dx+1)){
        zij = zi[[1]]
        yij = zij[,1]
        xij = zij[,-1]
      }

      nij = length(yij)
      f <- function(t){
        if(nij == 1){
          z1 = (yij-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                     /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))))*sqrt(2)*t
          z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
        }
        if(nij > 1){
          z1 = 0
          z2 = 0
          for (k in 1:nij) {
            z1 = z1 + (sqrt(2)*yij[k]*t-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                         /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*t)
            z2 = z2 + (yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)
                       -log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))
          }
        }
        return(exp(z2)*z1/sqrt(pi))
      }
      Inti = ghQuad(f,rule10)

      return(Inti)
    }
    denot_i = gh(g1t)/sqrt(pi)
    numet_i = gh(g2t)/sqrt(pi)
  }
  if(ni>1){
    g1t <- function(s){
      Inti = 1
      for (j in 1:ni) {
        zij = zi[[j]]
        if(length(zij)<=(dx+1)){
          zij = t(zij)
          yij = zij[,1]
          xij = zij[,-1]
          xij = t(xij)
        }
        if(length(zij)>(dx+1)){
          yij = zij[,1]
          xij = zij[,-1]
        }

        nij = length(yij)

        f <- function(t){
          if(nij == 1){
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z2 = 0
            for (k in 1:nij) {
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }
          return(exp(z2)/sqrt(pi))
        }
        Inti = Inti*ghQuad(f,rule10)
      }
      return(Inti)
    }
    g2t <- function(s){
      Inti = c()
      Inti_grad = c()
      for (j in 1:ni) {
        zij = zi[[j]]
        if(length(zij)<=(dx+1)){
          zij = t(zij)
          yij = zij[,1]
          xij = zij[,-1]
          xij = t(xij)
        }
        if(length(zij)>(dx+1)){
          yij = zij[,1]
          xij = zij[,-1]
        }

        nij = length(yij)

        ft <- function(t){
          if(nij == 1){
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z2 = 0
            for (k in 1:nij) {
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }
          return(exp(z2)/sqrt(pi))
        }
        Inti[j] = ghQuad(ft,rule10)

        ft_grad <- function(t){
          if(nij == 1){
            z1 = (sqrt(2)*yij*t-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                 /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*t)
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z1 = 0
            z2 = 0
            for (k in 1:nij) {
              z1 = z1 + (sqrt(2)*yij[k]*t-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                           /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*t)
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }
          return(exp(z2)*z1/sqrt(pi))
        }
        Inti_grad[j] = ghQuad(ft_grad,rule10)
      }
      val = 0
      for (j in 1:ni) {
        val = val + Inti_grad[j]*prod(Inti[-j])
      }
      return(val)
    }

    denot_i = gh(g1t)/sqrt(pi)
    numet_i = gh(g2t)/sqrt(pi)
  }
  valt_i = numet_i/denot_i

  if(ni==1){
    g2s <- function(s){
      if(length(zi[[1]])<=(dx+1)){
        zij = t(zi)
        yij = zij[,1]
        xij = zij[,-1]
        xij = t(xij)
      }
      if(length(zi[[1]])>(dx+1)){
        zij = zi[[1]]
        yij = zij[,1]
        xij = zij[,-1]
      }

      nij = length(yij)
      f <- function(t){
        if(nij == 1){
          z1 = (sqrt(2)*yij*s-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                               /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
          z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
        }
        if(nij > 1){
          z1 = 0
          z2 = 0
          for (k in 1:nij) {
            z1 = z1 + (sqrt(2)*yij[k]*s-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                         /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
            z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
        }
        return(exp(z2)*z1/sqrt(pi))
      }
      Inti = ghQuad(f,rule10)

      return(Inti)
    }
    numes_i = gh(g2s)/sqrt(pi)
  }
  if(ni>1){
    g2s <- function(s){
      Inti = c()
      Inti_grad = c()
      for (j in 1:ni) {
        zij = zi[[j]]
        if(length(zij)<=(dx+1)){
          zij = t(zij)
          yij = zij[,1]
          xij = zij[,-1]
          xij = t(xij)
        }
        if(length(zij)>(dx+1)){
          yij = zij[,1]
          xij = zij[,-1]
        }

        nij = length(yij)

        fs <- function(t){
          if(nij == 1){
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z2 = 0
            for (k in 1:nij) {
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }
          return(exp(z2)/sqrt(pi))
        }
        Inti[j] = ghQuad(fs,rule10)

        fs_grad <- function(t){
          if(nij == 1){
            z1 = (sqrt(2)*yij*s-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                 /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z1 = 0
            z2 = 0
            for (k in 1:nij) {
              z1 = z1 + (sqrt(2)*yij[k]*s-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                           /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }
          return(exp(z2)*z1/sqrt(pi))
        }
        Inti_grad[j] = ghQuad(fs_grad,rule10)
      }
      val = 0
      for (j in 1:ni) {
        val = val + Inti_grad[j]*prod(Inti[-j])
      }
      return(val)
    }
    numes_i = gh(g2s)/sqrt(pi)
  }

  vals_i = numes_i/denot_i


  if(ni==1){
    g2b <- function(s){
      if(length(zi[[1]])<=(dx+1)){
        zij = t(zi)
        yij = zij[,1]
        xij = zij[,-1]
        xij = t(xij)
      }
      if(length(zi[[1]])>(dx+1)){
        zij = zi[[1]]
        yij = zij[,1]
        xij = zij[,-1]
      }

      nij = length(yij)
      f <- function(t){
        if(nij == 1){
          z1 = (yij - exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij
          z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
        }
        if(nij > 1){
          z1 = 0
          z2 = 0
          for (k in 1:nij) {
            z1 = z1 + (yij[k] - exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                       /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij[k,]
            z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
        }
        return(exp(z2)*z1/sqrt(pi))
      }
      Inti = gh(f)

      return(Inti)
    }
    numeb_i = gh(g2b)/sqrt(pi)
  }
  if(ni>1){
    g2b <- function(s){
      Inti = c()
      Inti_grad = matrix(NA,ni,dx)
      for (j in 1:ni) {
        zij = zi[[j]]
        if(length(zij)<=(dx+1)){
          zij = t(zij)
          yij = zij[,1]
          xij = zij[,-1]
          xij = t(xij)
        }
        if(length(zij)>(dx+1)){
          yij = zij[,1]
          xij = zij[,-1]
        }

        nij = length(yij)


        ft <- function(t){
          if(nij == 1){
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z2 = 0
            for (k in 1:nij) {
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }
          return(exp(z2)/sqrt(pi))
        }
        Inti[j] = gh(ft)

        fb_grad <- function(t){
          if(nij == 1){
            z1 = (yij - exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                  /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z1 = 0
            z2 = 0
            for (k in 1:nij) {
              z1 = z1 + (yij[k] - exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                         /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij[k,]
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }

          return(exp(z2)*z1/sqrt(pi))
        }
        Inti_grad[j,] = gh(fb_grad)
      }
      val = rep(0,dx)
      for (j in 1:ni) {
        val = val + Inti_grad[j,]*prod(Inti[-j])
      }
      return(val)
    }
    numeb_i = gh(g2b)/sqrt(pi)
  }

  valb_i = numeb_i/denot_i

  return(c(valt_i,vals_i,valb_i,numet_i,denot_i,numes_i,numeb_i))
}

r = length(pisub)
val = matrix(NA,r,dx+2+3+dx)
#tmp = proc.time()
for (i in 1:r) {
  val[i,] = cluster_i(yxsub[[i]])
}
#print(proc.time()-tmp)
psi_0 = val[,1:(dx+2)]

time_psi_0 = proc.time() - tmp

apph_fun <- function(xi){

  cluster_i_h <- function(zi){
    if(length(unlist(zi))==(dx+1)){
      ni = 1
    }
    if(length(unlist(zi))>(dx+1)){
      ni = length(zi)
    }

    if(ni==1){
      if(length(zi[[1]])<=(dx+1)){
        zij = t(zi)
        yij = zij[,1]
        xij = zij[,-1]
        xij = t(xij)
      }
      if(length(zi[[1]])>(dx+1)){
        zij = zi[[1]]
        yij = zij[,1]
        xij = zij[,-1]
      }

      hxy_i = colSums(as.vector(yij-exp(xij%*%xi)/(1+exp(xij%*%xi)))*xij)
    }
    if(ni>1){
      hxy_i = 0
      for (j in 1:ni) {
        zij = zi[[j]]
        if(length(zij)<=(dx+1)){
          zij = t(zij)
          yij = zij[,1]
          xij = zij[,-1]
          xij = t(xij)
        }
        if(length(zij)>(dx+1)){
          yij = zij[,1]
          xij = zij[,-1]
        }
        hxy_i = hxy_i + colSums(as.vector(yij-exp(xij%*%xi)/(1+exp(xij%*%xi)))*xij)
      }
    }
    return(hxy_i)
  }
  hxy_0 <- t(sapply(yxsub, cluster_i_h))

  B = MASS::ginv(t(hxy_0)%*%hxy_0)%*%(t(hxy_0)%*%psi_0)

  val = mean(rowSums((psi_0 - hxy_0%*%B)^2))

  return(val)
}
tmp = proc.time()
xi = nlminb(start_theta[-c(1,2)],apph_fun,lower = c(0,rep(-Inf,dx)))$par
time_B = proc.time() - tmp


##############################################################
tmp = proc.time()
theta_rMAS_apph_wht_uni = getGMM_rMAS_apph_wht_Logit(YXsub_uni, YX, UNIsub, id_uni_ind, theta_wht_uni, xi)
time_rMAS_apph_wht_est_uni = proc.time()-tmp

time_rMAS_apph_uni = time_wht_uni + time_rMAS_apph_wht_est_uni + time_B

tmp = proc.time()
theta_rMAS_xy_wht_uni = getGMM_rMAS_xy_wht_Logit(YXsub_uni, YX, UNIsub, id_uni_ind, theta_wht_uni)
time_rMAS_xy_wht_est_uni = proc.time()-tmp

time_rMAS_xy_uni = time_wht_uni + time_rMAS_xy_wht_est_uni

######### esd
para1 = theta_wht_uni[1]
para2 = theta_wht_uni[2]
para3 = theta_wht_uni[-(1:2)]

rule10 = gaussHermiteData(10)
gh <- function(fun){
  a = fun(rule10$x[1]) * rule10$w[1]
  for (j in 2:10) {
    a = a + fun(rule10$x[j]) * rule10$w[j]
  }
  return(a)
}

cluster_i <- function(zi){
  if(length(unlist(zi))==(dx+1)){
    ni = 1
  }
  if(length(unlist(zi))>(dx+1)){
    ni = length(zi)
  }

  if(ni==1){
    g1t <- function(s){
      if(length(zi[[1]])<=(dx+1)){
        zij = t(zi)
        yij = zij[,1]
        xij = zij[,-1]
        xij = t(xij)
      }
      if(length(zi[[1]])>(dx+1)){
        zij = zi[[1]]
        yij = zij[,1]
        xij = zij[,-1]
      }

      nij = length(yij)
      f <- function(t){
        if(nij == 1){
          z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
        }
        if(nij > 1){
          z2 = 0
          for (k in 1:nij) {
            z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
        }
        return(exp(z2)/sqrt(pi))
      }
      Inti = ghQuad(f,rule10)

      return(Inti)
    }
    g2t <- function(s){
      if(length(zi[[1]])<=(dx+1)){
        zij = t(zi)
        yij = zij[,1]
        xij = zij[,-1]
        xij = t(xij)
      }
      if(length(zi[[1]])>(dx+1)){
        zij = zi[[1]]
        yij = zij[,1]
        xij = zij[,-1]
      }

      nij = length(yij)
      f <- function(t){
        if(nij == 1){
          z1 = (yij-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                     /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))))*sqrt(2)*t
          z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
        }
        if(nij > 1){
          z1 = 0
          z2 = 0
          for (k in 1:nij) {
            z1 = z1 + (sqrt(2)*yij[k]*t-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                         /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*t)
            z2 = z2 + (yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)
                       -log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))
          }
        }
        return(exp(z2)*z1/sqrt(pi))
      }
      Inti = ghQuad(f,rule10)

      return(Inti)
    }
    denot_i = gh(g1t)/sqrt(pi)
    numet_i = gh(g2t)/sqrt(pi)
  }
  if(ni>1){
    g1t <- function(s){
      Inti = 1
      for (j in 1:ni) {
        zij = zi[[j]]
        if(length(zij)<=(dx+1)){
          zij = t(zij)
          yij = zij[,1]
          xij = zij[,-1]
          xij = t(xij)
        }
        if(length(zij)>(dx+1)){
          yij = zij[,1]
          xij = zij[,-1]
        }

        nij = length(yij)

        f <- function(t){
          if(nij == 1){
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z2 = 0
            for (k in 1:nij) {
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }
          return(exp(z2)/sqrt(pi))
        }
        Inti = Inti*ghQuad(f,rule10)
      }
      return(Inti)
    }
    g2t <- function(s){
      Inti = c()
      Inti_grad = c()
      for (j in 1:ni) {
        zij = zi[[j]]
        if(length(zij)<=(dx+1)){
          zij = t(zij)
          yij = zij[,1]
          xij = zij[,-1]
          xij = t(xij)
        }
        if(length(zij)>(dx+1)){
          yij = zij[,1]
          xij = zij[,-1]
        }

        nij = length(yij)

        ft <- function(t){
          if(nij == 1){
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z2 = 0
            for (k in 1:nij) {
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }
          return(exp(z2)/sqrt(pi))
        }
        Inti[j] = ghQuad(ft,rule10)

        ft_grad <- function(t){
          if(nij == 1){
            z1 = (sqrt(2)*yij*t-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                 /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*t)
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z1 = 0
            z2 = 0
            for (k in 1:nij) {
              z1 = z1 + (sqrt(2)*yij[k]*t-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                           /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*t)
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }
          return(exp(z2)*z1/sqrt(pi))
        }
        Inti_grad[j] = ghQuad(ft_grad,rule10)
      }
      val = 0
      for (j in 1:ni) {
        val = val + Inti_grad[j]*prod(Inti[-j])
      }
      return(val)
    }

    denot_i = gh(g1t)/sqrt(pi)
    numet_i = gh(g2t)/sqrt(pi)
  }
  valt_i = numet_i/denot_i

  if(ni==1){
    g2s <- function(s){
      if(length(zi[[1]])<=(dx+1)){
        zij = t(zi)
        yij = zij[,1]
        xij = zij[,-1]
        xij = t(xij)
      }
      if(length(zi[[1]])>(dx+1)){
        zij = zi[[1]]
        yij = zij[,1]
        xij = zij[,-1]
      }

      nij = length(yij)
      f <- function(t){
        if(nij == 1){
          z1 = (sqrt(2)*yij*s-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                               /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
          z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
        }
        if(nij > 1){
          z1 = 0
          z2 = 0
          for (k in 1:nij) {
            z1 = z1 + (sqrt(2)*yij[k]*s-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                         /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
            z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
        }
        return(exp(z2)*z1/sqrt(pi))
      }
      Inti = ghQuad(f,rule10)

      return(Inti)
    }
    numes_i = gh(g2s)/sqrt(pi)
  }
  if(ni>1){
    g2s <- function(s){
      Inti = c()
      Inti_grad = c()
      for (j in 1:ni) {
        zij = zi[[j]]
        if(length(zij)<=(dx+1)){
          zij = t(zij)
          yij = zij[,1]
          xij = zij[,-1]
          xij = t(xij)
        }
        if(length(zij)>(dx+1)){
          yij = zij[,1]
          xij = zij[,-1]
        }

        nij = length(yij)

        fs <- function(t){
          if(nij == 1){
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z2 = 0
            for (k in 1:nij) {
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }
          return(exp(z2)/sqrt(pi))
        }
        Inti[j] = ghQuad(fs,rule10)

        fs_grad <- function(t){
          if(nij == 1){
            z1 = (sqrt(2)*yij*s-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                 /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z1 = 0
            z2 = 0
            for (k in 1:nij) {
              z1 = z1 + (sqrt(2)*yij[k]*s-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                           /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }
          return(exp(z2)*z1/sqrt(pi))
        }
        Inti_grad[j] = ghQuad(fs_grad,rule10)
      }
      val = 0
      for (j in 1:ni) {
        val = val + Inti_grad[j]*prod(Inti[-j])
      }
      return(val)
    }
    numes_i = gh(g2s)/sqrt(pi)
  }

  vals_i = numes_i/denot_i


  if(ni==1){
    g2b <- function(s){
      if(length(zi[[1]])<=(dx+1)){
        zij = t(zi)
        yij = zij[,1]
        xij = zij[,-1]
        xij = t(xij)
      }
      if(length(zi[[1]])>(dx+1)){
        zij = zi[[1]]
        yij = zij[,1]
        xij = zij[,-1]
      }

      nij = length(yij)
      f <- function(t){
        if(nij == 1){
          z1 = (yij - exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij
          z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
        }
        if(nij > 1){
          z1 = 0
          z2 = 0
          for (k in 1:nij) {
            z1 = z1 + (yij[k] - exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                       /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij[k,]
            z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
        }
        return(exp(z2)*z1/sqrt(pi))
      }
      Inti = gh(f)

      return(Inti)
    }
    numeb_i = gh(g2b)/sqrt(pi)
  }
  if(ni>1){
    g2b <- function(s){
      Inti = c()
      Inti_grad = matrix(NA,ni,dx)
      for (j in 1:ni) {
        zij = zi[[j]]
        if(length(zij)<=(dx+1)){
          zij = t(zij)
          yij = zij[,1]
          xij = zij[,-1]
          xij = t(xij)
        }
        if(length(zij)>(dx+1)){
          yij = zij[,1]
          xij = zij[,-1]
        }

        nij = length(yij)


        ft <- function(t){
          if(nij == 1){
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z2 = 0
            for (k in 1:nij) {
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }
          return(exp(z2)/sqrt(pi))
        }
        Inti[j] = gh(ft)

        fb_grad <- function(t){
          if(nij == 1){
            z1 = (yij - exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                  /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z1 = 0
            z2 = 0
            for (k in 1:nij) {
              z1 = z1 + (yij[k] - exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                         /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij[k,]
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }

          return(exp(z2)*z1/sqrt(pi))
        }
        Inti_grad[j,] = gh(fb_grad)
      }
      val = rep(0,dx)
      for (j in 1:ni) {
        val = val + Inti_grad[j,]*prod(Inti[-j])
      }
      return(val)
    }
    numeb_i = gh(g2b)/sqrt(pi)
  }

  valb_i = numeb_i/denot_i

  return(c(valt_i,vals_i,valb_i,numet_i,denot_i,numes_i,numeb_i))
}

r = length(UNIsub)
val = matrix(NA,r,dx+2+3+dx)

for (i in 1:r) {
  val[i,] = cluster_i(YXsub_uni[[i]])
}

psi_sub = val[,1:(dx+2)]

cluster_i_G11t <- function(zi){
  if(length(unlist(zi))==(dx+1)){
    ni = 1
  }
  if(length(unlist(zi))>(dx+1)){
    ni = length(zi)
  }

  if(ni==1){
    g11t <- function(s){
      if(length(zi[[1]])<=(dx+1)){
        zij = t(zi)
        yij = zij[,1]
        xij = zij[,-1]
        xij = t(xij)
      }
      if(length(zi[[1]])>(dx+1)){
        zij = zi[[1]]
        yij = zij[,1]
        xij = zij[,-1]
      }

      nij = length(yij)
      f <- function(t){
        if(nij == 1){
          z1 = (sqrt(2)*yij*t-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                               /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*t)
          z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          z3 = - (2*t^2)*exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)/((1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))^2)
        }
        if(nij > 1){
          z1 = 0
          z2 = 0
          z3 = 0
          for (k in 1:nij) {
            z1 = z1 + (sqrt(2)*yij[k]*t-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                         /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*t)
            z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            z3 = z3 - (2*t^2)*exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)/((1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))^2)
          }
        }
        return((exp(z2)*z1*z1+exp(z2)*z3)/sqrt(pi))
      }
      Inti = ghQuad(f,rule10)

      return(Inti)
    }
    g11t_nume1_i = gh(g11t)/sqrt(pi)
  }
  if(ni>1){
    g11t <- function(s){
      Inti = c()
      Inti_grad = c()
      Inti_hesi = c()
      for (j in 1:ni) {
        zij = zi[[j]]
        if(length(zij)<=(dx+1)){
          zij = t(zij)
          yij = zij[,1]
          xij = zij[,-1]
          xij = t(xij)
        }
        if(length(zij)>(dx+1)){
          yij = zij[,1]
          xij = zij[,-1]
        }

        nij = length(yij)
        ft <- function(t){
          if(nij == 1){
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z2 = 0
            for (k in 1:nij) {
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }
          return(exp(z2)/sqrt(pi))
        }
        Inti[j] = ghQuad(ft,rule10)

        ft_grad <- function(t){
          if(nij == 1){
            z1 = (sqrt(2)*yij*t-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                 /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*t)
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z1 = 0
            z2 = 0
            for (k in 1:nij) {
              z1 = z1 + (sqrt(2)*yij[k]*s-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                           /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }
          return(exp(z2)*z1/sqrt(pi))
        }
        Inti_grad[j] = ghQuad(ft_grad,rule10)

        ft_hesi <- function(t){
          if(nij == 1){
            z1 = (sqrt(2)*yij*t-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                 /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*t)
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            z3 = - (2*t^2)*exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)/((1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))^2)
          }
          if(nij > 1){
            z1 = 0
            z2 = 0
            z3 = 0
            for (k in 1:nij) {
              z1 = z1 + (sqrt(2)*yij[k]*t-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                           /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*t)
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
              z3 = z3 - (2*t^2)*exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)/((1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))^2)
            }
          }
          return((exp(z2)*z1*z1+exp(z2)*z3)/sqrt(pi))
        }
        Inti_hesi[j] = ghQuad(ft_hesi,rule10)
      }

      val = 0
      for (j in 1:ni) {
        tmp= 0
        se = 1:ni
        for (k in se[-j]) {
          tmp = tmp + Inti_grad[k]*prod(Inti[-c(j,k)])
        }
        val = val + Inti_hesi[j]*prod(Inti[-j]) + Inti_grad[j]*tmp
      }
      return(val)

    }
    g11t_nume1_i = gh(g11t)/sqrt(pi)
  }

  return(g11t_nume1_i)
}

val1_numet = val[,dx+3]
val1_denot = val[,dx+4]

val11t <- sapply(YXsub_uni, cluster_i_G11t)
G1_11t_tilde = sum((1/UNIsub)*((val11t*val1_denot-val1_numet^2)/(val1_denot^2)))/N


cluster_i_G11s <- function(zi){
  if(length(unlist(zi))==(dx+1)){
    ni = 1
  }
  if(length(unlist(zi))>(dx+1)){
    ni = length(zi)
  }

  if(ni==1){
    g11s <- function(s){
      if(length(zi[[1]])<=(dx+1)){
        zij = t(zi)
        yij = zij[,1]
        xij = zij[,-1]
        xij = t(xij)
      }
      if(length(zi[[1]])>(dx+1)){
        zij = zi[[1]]
        yij = zij[,1]
        xij = zij[,-1]
      }

      nij = length(yij)
      f <- function(t){
        if(nij == 1){
          z1 = (sqrt(2)*yij*s-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                               /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
          z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          z3 = - (2*s^2)*exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)/((1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))^2)

        }
        if(nij > 1){
          z1 = 0
          z2 = 0
          z3 = 0
          for (k in 1:nij) {
            z1 = z1 + (sqrt(2)*yij[k]*s-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                         /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
            z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            z3 = z3 - (2*s^2)*exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)/((1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))^2)
          }
        }
        return((exp(z2)*z1*z1+exp(z2)*z3)/sqrt(pi))
      }
      Inti = ghQuad(f,rule10)

      return(Inti)
    }
    g11s_nume1_i = gh(g11s)/sqrt(pi)
  }
  if(ni>1){
    g11s <- function(s){
      Inti = c()
      Inti_grad = c()
      Inti_hesi = c()
      for (j in 1:ni) {
        zij = zi[[j]]
        if(length(zij)<=(dx+1)){
          zij = t(zij)
          yij = zij[,1]
          xij = zij[,-1]
          xij = t(xij)
        }
        if(length(zij)>(dx+1)){
          yij = zij[,1]
          xij = zij[,-1]
        }

        nij = length(yij)

        fs <- function(t){
          if(nij == 1){
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z2 = 0
            for (k in 1:nij) {
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }
          return(exp(z2)/sqrt(pi))
        }
        Inti[j] = ghQuad(fs,rule10)

        fs_grad <- function(t){
          if(nij == 1){
            z1 = (sqrt(2)*yij*s-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                 /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z1 = 0
            z2 = 0
            for (k in 1:nij) {
              z1 = z1 + (sqrt(2)*yij[k]*s-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                           /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }
          return(exp(z2)*z1/sqrt(pi))
        }
        Inti_grad[j] = ghQuad(fs_grad,rule10)

        fs_hesi <- function(t){
          if(nij == 1){
            z1 = (sqrt(2)*yij*s-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                 /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            z3 = - (2*s^2)*exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)/((1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))^2)
          }
          if(nij > 1){
            z1 = 0
            z2 = 0
            z3 = 0
            for (k in 1:nij) {
              z1 = z1 + (sqrt(2)*yij[k]*s-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                           /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
              z3 = z3 - (2*s^2)*exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)/((1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))^2)
            }
          }
          return((exp(z2)*z1*z1+exp(z2)*z3)/sqrt(pi))
        }
        Inti_hesi[j] = ghQuad(fs_hesi,rule10)
      }

      val = 0
      for (j in 1:ni) {
        tmp= 0
        se = 1:ni
        for (k in se[-j]) {
          tmp = tmp + Inti_grad[k]*prod(Inti[-c(j,k)])
        }
        val = val + Inti_hesi[j]*prod(Inti[-j]) + Inti_grad[j]*tmp
      }
      return(val)
    }
    g11s_nume1_i = gh(g11s)/sqrt(pi)
  }

  return(g11s_nume1_i)
}


val1_numes = val[,dx+5]

val11s <- sapply(YXsub_uni, cluster_i_G11s)
G1_11s_tilde = sum((1/UNIsub)*((val11s*val1_denot-val1_numes^2)/(val1_denot^2)))/N

cluster_i_G1st <- function(zi){
  if(length(unlist(zi))==(dx+1)){
    ni = 1
  }
  if(length(unlist(zi))>(dx+1)){
    ni = length(zi)
  }

  if(ni==1){
    g1st <- function(s){
      if(length(zi[[1]])<=(dx+1)){
        zij = t(zi)
        yij = zij[,1]
        xij = zij[,-1]
        xij = t(xij)
      }
      if(length(zi[[1]])>(dx+1)){
        zij = zi[[1]]
        yij = zij[,1]
        xij = zij[,-1]
      }

      nij = length(yij)
      f <- function(t){
        if(nij == 1){
          z1 = (sqrt(2)*yij*s-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                               /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
          z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          z3 = (sqrt(2)*yij*t-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                               /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*t)
          z4 = - (2*t*s)*exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)/((1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))^2)
        }
        if(nij > 1){
          z1 = 0
          z2 = 0
          z3 = 0
          z4 = 0
          for (k in 1:nij) {
            z1 = z1 + (sqrt(2)*yij[k]*s-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                         /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
            z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            z3 = z3 + (sqrt(2)*yij[k]*t-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                         /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*t)
            z4 = z4 - (2*t*s)*exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)/((1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))^2)
          }
        }
        return((exp(z2)*z1*z3+exp(z2)*z4)/sqrt(pi))
      }
      Inti = ghQuad(f,rule10)

      return(Inti)
    }
    g1st_nume1_i = gh(g1st)/sqrt(pi)
  }
  if(ni>1){
    g1st <- function(s){
      Inti = c()
      Inti_grad_t = c()
      Inti_grad_s = c()
      Inti_hesi = c()
      for (j in 1:ni) {
        zij = zi[[j]]
        if(length(zij)<=(dx+1)){
          zij = t(zij)
          yij = zij[,1]
          xij = zij[,-1]
          xij = t(xij)
        }
        if(length(zij)>(dx+1)){
          yij = zij[,1]
          xij = zij[,-1]
        }

        nij = length(yij)


        fs <- function(t){
          if(nij == 1){
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z2 = 0
            for (k in 1:nij) {
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }
          return(exp(z2)/sqrt(pi))
        }
        Inti[j] = ghQuad(fs,rule10)

        ft_grad <- function(t){
          if(nij == 1){
            z1 = (sqrt(2)*yij*t-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                 /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*t)
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z1 = 0
            z2 = 0
            for (k in 1:nij) {
              z1 = z1 + (sqrt(2)*yij[k]*s-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                           /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }
          return(exp(z2)*z1/sqrt(pi))
        }
        Inti_grad_t[j] = ghQuad(ft_grad,rule10)

        fs_grad <- function(t){
          if(nij == 1){
            z1 = (sqrt(2)*yij*s-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                 /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z1 = 0
            z2 = 0
            for (k in 1:nij) {
              z1 = z1 + (sqrt(2)*yij[k]*s-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                           /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }
          return(exp(z2)*z1/sqrt(pi))
        }
        Inti_grad_s[j] = ghQuad(fs_grad,rule10)

        fts_hesi <- function(t){
          if(nij == 1){
            z1 = (sqrt(2)*yij*s-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                 /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            z3 = (sqrt(2)*yij*t-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                 /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*t)
            z4 = - (2*t*s)*exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)/((1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))^2)
          }
          if(nij > 1){
            z1 = 0
            z2 = 0
            z3 = 0
            z4 = 0
            for (k in 1:nij) {
              z1 = z1 + (sqrt(2)*yij[k]*s-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                           /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
              z3 = z3 + (sqrt(2)*yij[k]*t-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                           /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*t)
              z4 = z4 - (2*t*s)*exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)/((1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))^2)
            }
          }
          return((exp(z2)*z1*z3+exp(z2)*z4)/sqrt(pi))
        }
        Inti_hesi[j] = ghQuad(fts_hesi,rule10)
      }

      val = 0
      for (j in 1:ni) {
        tmp= 0
        se = 1:ni
        for (k in se[-j]) {
          tmp = tmp + Inti_grad_s[k]*prod(Inti[-c(j,k)])
        }
        val = val + Inti_hesi[j]*prod(Inti[-j]) + Inti_grad_t[j]*tmp
      }
      return(val)
    }
    g1st_nume1_i = gh(g1st)/sqrt(pi)
  }

  return(g1st_nume1_i)
}

val1st <- sapply(YXsub_uni, cluster_i_G1st)
G1_1st_tilde = sum((1/UNIsub)*((val1st*val1_denot-val1_numes*val1_numet)/(val1_denot^2)))/N

cluster_i_G12tb <- function(zi){
  if(length(unlist(zi))==(dx+1)){
    ni = 1
  }
  if(length(unlist(zi))>(dx+1)){
    ni = length(zi)
  }

  if(ni==1){
    g12tb <- function(s){
      if(length(zi[[1]])<=(dx+1)){
        zij = t(zi)
        yij = zij[,1]
        xij = zij[,-1]
        xij = t(xij)
      }
      if(length(zi[[1]])>(dx+1)){
        zij = zi[[1]]
        yij = zij[,1]
        xij = zij[,-1]
      }

      nij = length(yij)
      f <- function(t){
        if(nij == 1){
          z1 = (sqrt(2)*yij*t-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                               /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*t)
          z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          z3 = (yij-exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij
          z4 = - (sqrt(2)*t*xij)*exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)/((1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))^2)
        }
        if(nij > 1){
          z1 = 0
          z2 = 0
          z3 = 0
          z4 = 0
          for (k in 1:nij) {
            z1 = z1 + (sqrt(2)*yij[k]*t-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                         /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*t)
            z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            z3 = z3 +(yij[k]-exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                      /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij[k,]
            z4 = z4 - (sqrt(2)*t*xij[k,])*exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)/((1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))^2)
          }
        }
        return((exp(z2)*z1*z3+exp(z2)*z4)/sqrt(pi))
      }
      Inti = gh(f)

      return(Inti)
    }
    valtb_i = gh(g12tb)/sqrt(pi)
  }
  if(ni>1){
    g12tb <- function(s){
      Inti = c()
      Inti_grad_t = c()
      Inti_grad_b = matrix(NA,ni,dx)
      Inti_hesi = matrix(NA,ni,dx)
      for (j in 1:ni) {
        zij = zi[[j]]
        if(length(zij)<=(dx+1)){
          zij = t(zij)
          yij = zij[,1]
          xij = zij[,-1]
          xij = t(xij)
        }
        if(length(zij)>(dx+1)){
          yij = zij[,1]
          xij = zij[,-1]
        }

        nij = length(yij)

        ft <- function(t){
          if(nij == 1){
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z2 = 0
            for (k in 1:nij) {
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }
          return(exp(z2)/sqrt(pi))
        }
        Inti[j] = ghQuad(ft,rule10)

        ft_grad <- function(t){
          if(nij == 1){
            z1 = (sqrt(2)*yij*t-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                 /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*t)
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z1 = 0
            z2 = 0
            for (k in 1:nij) {
              z1 = z1 + (sqrt(2)*yij[k]*t-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                           /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*t)
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }
          return(exp(z2)*z1/sqrt(pi))
        }
        Inti_grad_t[j] = ghQuad(ft_grad,rule10)

        fb_grad <- function(t){
          if(nij == 1){
            z1 = (yij - exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                  /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z1 = 0
            z2 = 0
            for (k in 1:nij) {
              z1 = z1 + (yij[k] - exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                         /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij[k,]
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }

          return(exp(z2)*z1/sqrt(pi))
        }
        Inti_grad_b[j,] = gh(fb_grad)

        ftb_hesi <- function(t){
          if(nij == 1){
            z1 = (sqrt(2)*yij*t-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                 /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*t)
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            z3 = (yij-exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                  /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij
            z4 = - (sqrt(2)*t*xij)*exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)/((1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))^2)
          }
          if(nij > 1){
            z1 = 0
            z2 = 0
            z3 = 0
            z4 = 0
            for (k in 1:nij) {
              z1 = z1 + (sqrt(2)*yij[k]*t-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                           /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*t)
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
              z3 = z3 +(yij[k] - exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                        /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij[k,]
              z4 = z4 - (sqrt(2)*t*xij[k,])*exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)/((1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))^2)
            }
          }
          return((exp(z2)*z1*z3+exp(z2)*z4)/sqrt(pi))
        }
        Inti_hesi[j,] = gh(ftb_hesi)
      }
      val = rep(0,dx)
      for (j in 1:ni) {
        tmp= rep(0,dx)
        se = 1:ni
        for (k in se[-j]) {
          tmp = tmp + Inti_grad_b[k,]*prod(Inti[-c(j,k)])
        }
        val = val + Inti_hesi[j,]*prod(Inti[-j]) + Inti_grad_t[j]*tmp
      }
      return(val)
    }
    valtb_i = gh(g12tb)/sqrt(pi)
  }

  return(valtb_i)
}

val12t = matrix(NA,r,dx)
for (i in 1:r) {
  val12t[i,] = cluster_i_G12tb(YXsub_uni[[i]])
}
#val12 = t(sapply(YXsub_uni, cluster_i_G12tb))
val2_numeb = val[,(dx+6):(dx+5+dx)]

G1_12tb_tilde = colSums((1/UNIsub)*((val1_denot*val12t-val1_numet*val2_numeb)/(val1_denot^2)))/N

cluster_i_G12sb <- function(zi){
  if(length(unlist(zi))==(dx+1)){
    ni = 1
  }
  if(length(unlist(zi))>(dx+1)){
    ni = length(zi)
  }

  if(ni==1){
    g12sb <- function(s){
      if(length(zi[[1]])<=(dx+1)){
        zij = t(zi)
        yij = zij[,1]
        xij = zij[,-1]
        xij = t(xij)
      }
      if(length(zi[[1]])>(dx+1)){
        zij = zi[[1]]
        yij = zij[,1]
        xij = zij[,-1]
      }

      nij = length(yij)
      f <- function(t){
        if(nij == 1){
          z1 = (sqrt(2)*yij*s-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                               /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
          z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          z3 = (yij-exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij
          z4 = - (sqrt(2)*s*xij)*exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)/((1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))^2)
        }
        if(nij > 1){
          z1 = 0
          z2 = 0
          z3 = 0
          z4 = 0
          for (k in 1:nij) {
            z1 = z1 + (sqrt(2)*yij[k]*s-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                         /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
            z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            z3 = z3 +(yij[k]-exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                      /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij[k,]
            z4 = z4 - (sqrt(2)*s*xij[k,])*exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)/((1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))^2)
          }
        }
        return((exp(z2)*z1*z3+exp(z2)*z4)/sqrt(pi))
      }
      Inti = gh(f)

      return(Inti)
    }
    valsb_i = gh(g12sb)/sqrt(pi)
  }
  if(ni>1){
    g12sb <- function(s){
      Inti = c()
      Inti_grad_s = c()
      Inti_grad_b = matrix(NA,ni,dx)
      Inti_hesi = matrix(NA,ni,dx)
      for (j in 1:ni) {
        zij = zi[[j]]
        if(length(zij)<=(dx+1)){
          zij = t(zij)
          yij = zij[,1]
          xij = zij[,-1]
          xij = t(xij)
        }
        if(length(zij)>(dx+1)){
          yij = zij[,1]
          xij = zij[,-1]
        }

        nij = length(yij)


        fs <- function(t){
          if(nij == 1){
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z2 = 0
            for (k in 1:nij) {
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }
          return(exp(z2)/sqrt(pi))
        }
        Inti[j] = ghQuad(fs,rule10)


        fs_grad <- function(t){
          if(nij == 1){
            z1 = (sqrt(2)*yij*s-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                 /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z1 = 0
            z2 = 0
            for (k in 1:nij) {
              z1 = z1 + (sqrt(2)*yij[k]*s-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                           /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }
          return(exp(z2)*z1/sqrt(pi))
        }
        Inti_grad_s[j] = ghQuad(fs_grad,rule10)


        fb_grad <- function(t){
          if(nij == 1){
            z1 = (yij - exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                  /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z1 = 0
            z2 = 0
            for (k in 1:nij) {
              z1 = z1 + (yij[k] - exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                         /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij[k,]
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }

          return(exp(z2)*z1/sqrt(pi))
        }
        Inti_grad_b[j,] = gh(fb_grad)

        fsb_hesi <- function(t){
          if(nij == 1){
            z1 = (sqrt(2)*yij*s-(exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                 /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            z3 = (yij-exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                  /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij
            z4 = - (sqrt(2)*s*xij)*exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)/((1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))^2)
          }
          if(nij > 1){
            z1 = 0
            z2 = 0
            z3 = 0
            z4 = 0
            for (k in 1:nij) {
              z1 = z1 + (sqrt(2)*yij[k]*s-(exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                                           /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*sqrt(2)*s)
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
              z3 = z3 +(yij[k]-exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                        /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij[k,]
              z4 = z4 - (sqrt(2)*s*xij[k,])*exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)/((1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))^2)
            }
          }
          return((exp(z2)*z1*z3+exp(z2)*z4)/sqrt(pi))
        }
        Inti_hesi[j,] = gh(fsb_hesi)
      }
      val = rep(0,dx)
      for (j in 1:ni) {
        tmp= 0
        se = 1:ni
        for (k in se[-j]) {
          tmp = tmp + Inti_grad_b[k,]*prod(Inti[-c(j,k)])
        }
        val = val + Inti_hesi[j,]*prod(Inti[-j]) + Inti_grad_s[j]*tmp
      }
      return(val)
    }
    valsb_i = gh(g12sb)/sqrt(pi)
  }

  return(valsb_i)
}

val12s = t(sapply(YXsub_uni, cluster_i_G12sb))
val2_numeb = val[,(dx+6):(dx+5+dx)]

G1_12sb_tilde = colSums((1/UNIsub)*((val1_denot*val12s-val1_numes*val2_numeb)/(val1_denot^2)))/N


cluster_i_Gbb <- function(zi){
  if(length(unlist(zi))==(dx+1)){
    ni = 1
  }
  if(length(unlist(zi))>(dx+1)){
    ni = length(zi)
  }
  if(ni==1){
    gbb <- function(s){
      if(length(zi[[1]])<=(dx+1)){
        zij = t(zi)
        yij = zij[,1]
        xij = zij[,-1]
        xij = t(xij)
      }
      if(length(zi[[1]])>(dx+1)){
        zij = zi[[1]]
        yij = zij[,1]
        xij = zij[,-1]
      }

      nij = length(yij)
      f <- function(t){
        if(nij == 1){
          z1 = (yij - exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*t(xij)
          z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          z3 = (yij - exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*t(xij)
          z4 = -(t(xij)%*%xij)*exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)/((1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))^2)
        }
        if(nij > 1){
          z1 = 0
          z2 = 0
          z3 = 0
          z4 = 0
          for (k in 1:nij) {
            z1 = z1 + (yij[k] - exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                       /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij[k,]
            z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            z3 = z3 + (yij[k] - exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                       /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij[k,]
            z4 = z4 - (xij[k,]%*%t(xij[k,]))*exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)/((1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))^2)
          }
        }
        return((exp(z2)*z1%*%t(z3)+exp(z2)*z4)/sqrt(pi))
      }
      Inti = gh(f)

      return(Inti)
    }
    valbb_i = gh(gbb)/sqrt(pi)
  }
  if(ni>1){
    gbb <- function(s){
      Inti = c()
      Inti_grad_b = matrix(NA,ni,dx)
      Inti_hesi = array(NA,c(dx,dx,ni))
      for (j in 1:ni) {
        zij = zi[[j]]
        if(length(zij)<=(dx+1)){
          zij = t(zij)
          yij = zij[,1]
          xij = zij[,-1]
          xij = t(xij)
        }
        if(length(zij)>(dx+1)){
          yij = zij[,1]
          xij = zij[,-1]
        }

        nij = length(yij)

        fb <- function(t){
          if(nij == 1){
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z2 = 0
            for (k in 1:nij) {
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }
          return(exp(z2)/sqrt(pi))
        }
        Inti[j] = ghQuad(fb,rule10)

        fb_grad <- function(t){
          if(nij == 1){
            z1 = (yij - exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                  /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
          }
          if(nij > 1){
            z1 = 0
            z2 = 0
            for (k in 1:nij) {
              z1 = z1 + (yij[k] - exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                         /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij[k,]
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            }
          }

          return(exp(z2)*z1/sqrt(pi))
        }
        Inti_grad_b[j,] = gh(fb_grad)

        fbb_hesi <- function(t){
          if(nij == 1){
            z1 = (yij - exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                  /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij
            z2 = yij*as.vector(xij%*%para3) + sqrt(2)*yij*(para1*t+para2*s)-log(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
            z3 = (yij - exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                  /(1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij
            z4 = - (xij%*%t(xij))*exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)/((1+exp(as.vector(xij%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))^2)
          }
          if(nij > 1){
            z1 = 0
            z2 = 0
            z3 = 0
            z4 = 0
            for (k in 1:nij) {
              z1 = z1 +(yij[k] - exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                        /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij[k,]
              z2 = z2 + yij[k]*as.vector(xij[k,]%*%para3) + sqrt(2)*yij[k]*(para1*t+para2*s)-log(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))
              z3 = z3 +(yij[k] - exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)
                        /(1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)))*xij[k,]
              z4 = z4 - (xij[k,]%*%t(xij[k,]))*exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s)/((1+exp(as.vector(xij[k,]%*%para3)+sqrt(2)*para1*t+sqrt(2)*para2*s))^2)
            }
          }
          return((exp(z2)*z1%*%t(z3)+exp(z2)*z4)/sqrt(pi))
        }
        Inti_hesi[,,j] = gh(fbb_hesi)
      }
      val = matrix(0,dx,dx)
      for (j in 1:ni) {
        tmp= 0
        se = 1:ni
        for (k in se[-j]) {
          tmp = tmp + Inti_grad_b[k,]*prod(Inti[-c(j,k)])
        }
        val = val + Inti_hesi[,,j]*prod(Inti[-j]) + Inti_grad_b[j,]%*%t(tmp)
      }
      return(val)
    }
    valbb_i = gh(gbb)/sqrt(pi)
  }

  return(as.vector(valbb_i))
}
val22 = array(sapply(YXsub_uni, cluster_i_Gbb),c(dx,dx,sum(id_uni_ind)))

G1_22_tilde = matrix(NA,dx,dx)
for (d1 in 1:(dx)) {
  for (d2 in 1:(dx)) {
    G1_22_tilde[d1,d2] = sum((1/UNIsub)*(val1_denot*val22[d1,d2,]-val2_numeb[,d1]*val2_numeb[,d2])/(val1_denot^2))/N
  }
}

G1_tilde = rbind(cbind(G1_11t_tilde,G1_1st_tilde,t(G1_12tb_tilde)),
                 cbind(G1_1st_tilde,G1_11s_tilde,t(G1_12sb_tilde)),
                 cbind(G1_12tb_tilde,G1_12sb_tilde,G1_22_tilde))



Omega11 = (n/N/N)*t(as.vector(1/UNIsub/UNIsub)*psi_sub)%*%(psi_sub)
W_11 <- ginv(Omega11)

V_wht_uni <- (n^{-1})*ginv(G1_tilde%*%W_11%*%G1_tilde)
esd_wht_uni <- sqrt(diag(V_wht_uni))



cluster_i_h <- function(zi){
  if(length(unlist(zi))==(dx+1)){
    ni = 1
  }
  if(length(unlist(zi))>(dx+1)){
    ni = length(zi)
  }

  if(ni==1){
    if(length(zi[[1]])<=(dx+1)){
      zij = t(zi)
      yij = zij[,1]
      xij = zij[,-1]
      xij = t(xij)
    }
    if(length(zi[[1]])>(dx+1)){
      zij = zi[[1]]
      yij = zij[,1]
      xij = zij[,-1]
    }

    hxy_i = colSums(as.vector(yij-exp(xij%*%xi)/(1+exp(xij%*%xi)))*xij)
  }
  if(ni>1){
    hxy_i = 0
    for (j in 1:ni) {
      zij = zi[[j]]
      if(length(zij)<=(dx+1)){
        zij = t(zij)
        yij = zij[,1]
        xij = zij[,-1]
        xij = t(xij)
      }
      if(length(zij)>(dx+1)){
        yij = zij[,1]
        xij = zij[,-1]
      }
      hxy_i = hxy_i + colSums(as.vector(yij-exp(xij%*%xi)/(1+exp(xij%*%xi)))*xij)
    }
  }
  return(hxy_i)
}
hxy <- t(sapply(YX, cluster_i_h))
dh = dim(hxy)[2]
mu_hat = colMeans(hxy)
hxy_uni = hxy[id_uni_ind,]
phi_sub = hxy_uni - matrix(rep(mu_hat,r),r,dh,byrow = T)

G2_tilde = matrix(0,dh,dx+2)
G = rbind(G1_tilde, G2_tilde)
Omega11_tilde = (n/N/N)*t(as.vector(1/UNIsub/UNIsub)*psi_sub)%*%(psi_sub)
Omega12_tilde = (n/N/N)*t(as.vector((1/UNIsub)*(1/UNIsub-1))*psi_sub)%*%phi_sub
Omega22_tilde = (n/N/N)*t(as.vector((1/UNIsub)*(1/UNIsub-1))*phi_sub)%*%phi_sub

Omega_tilde = rbind(cbind(Omega11_tilde,Omega12_tilde),cbind(t(Omega12_tilde),Omega22_tilde))
W <- ginv(Omega_tilde)
V_as_star_uni <- (n^{-1})*ginv(t(G)%*%W%*%G)
esd_rMAS_apph_wht_uni <- sqrt(diag(V_as_star_uni))


# esd MAS-xy
cluster_i_h <- function(zi){
  if(length(unlist(zi))==(dx+1)){
    ni = 1
  }
  if(length(unlist(zi))>(dx+1)){
    ni = length(zi)
  }

  if(ni==1){
    if(length(zi[[1]])<=(dx+1)){
      zij = t(zi)
      yij = zij[,1]
      xij = zij[,-1]
      xij = t(xij)
    }
    if(length(zi[[1]])>(dx+1)){
      zij = zi[[1]]
      yij = zij[,1]
      xij = zij[,-1]
    }

    nij = length(yij)
    hxy_i = colSums(yij*xij)
  }
  if(ni>1){
    hxy_i = 0
    for (j in 1:ni) {
      zij = zi[[j]]
      if(length(zij)<=(dx+1)){
        zij = t(zij)
        yij = zij[,1]
        xij = zij[,-1]
        xij = t(xij)
      }
      if(length(zij)>(dx+1)){
        yij = zij[,1]
        xij = zij[,-1]
      }
      hxy_i = hxy_i + colSums(yij*xij)
    }
  }
  return(hxy_i)
}
hxy <- t(sapply(YX, cluster_i_h))

dh = dim(hxy)[2]
mu_hat = colMeans(hxy)
hxy_uni = hxy[id_uni_ind,]
r_uni= sum(id_uni_ind)

phi_sub = hxy_uni - matrix(rep(mu_hat,r_uni),r_uni,dh,byrow = T)

G2_tilde = matrix(0,dh,dx+2)
G = rbind(G1_tilde, G2_tilde)
Omega11_tilde = (n/N/N)*t(as.vector(1/UNIsub/UNIsub)*psi_sub)%*%(psi_sub)
Omega12_tilde = (n/N/N)*t(as.vector((1/UNIsub)*(1/UNIsub-1))*psi_sub)%*%phi_sub
Omega22_tilde = (n/N/N)*t(as.vector((1/UNIsub)*(1/UNIsub-1))*phi_sub)%*%phi_sub

Omega_tilde = rbind(cbind(Omega11_tilde,Omega12_tilde),cbind(t(Omega12_tilde),Omega22_tilde))
W <- ginv(Omega_tilde)
V_as_star_uni <- (n^{-1})*ginv(t(G)%*%W%*%G)
esd_rMAS_xy_wht_uni <- sqrt(diag(V_as_star_uni))


esd_whole = esd_wht_uni*(sqrt(n)/sqrt(N))

res.accu = data.frame(wht_uni = round(theta_wht_uni,3),
                      esd_wht_uni= round(esd_wht_uni,3),
                      MAS_xy_uni = round((theta_rMAS_xy_wht_uni),3),
                      esd_rMAS_xy_wht_uni = round(esd_rMAS_xy_wht_uni,3),
                      MAS_apph_uni = round((theta_rMAS_apph_wht_uni),3),
                      esd_rMAS_apph_wht_uni = round(esd_rMAS_apph_wht_uni,3))
print(res.accu)

res.time = data.frame(time_S_uni = time_wht_uni[[3]],
                      time_rMAS_xy_uni = time_rMAS_xy_uni[[3]],
                      time_rMAS_apph_uni = time_rMAS_apph_uni[[3]])
print(res.time)

time_ignore = proc.time()-tinit

print(time_ignore)


