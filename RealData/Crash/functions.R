library(MASS)

getMLE_whole_Logit <- function(yx, start){

  dx = 11
  rule10 = gaussHermiteData(10)
  gh <- function(fun){
    a = fun(rule10$x[1]) * rule10$w[1]
    for (j in 2:10) {
      a = a + fun(rule10$x[j]) * rule10$w[j]
    }
    return(a)
  }

  Qf <- function(para){
    para1 = para[1]
    para2 = para[2]
    para3 = para[-(1:2)]

    cluster_i <- function(zi){
      if(length(unlist(zi))==(dx+1)){
        ni = 1
      }
      if(length(unlist(zi))>(dx+1)){
        ni = length(zi)
      }

      if(ni==1){

        g <- function(s){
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
        val2_i = log(gh(g)/sqrt(pi))
      }
      if(ni>1){
        g <- function(s){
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

        val2_i = log(gh(g)/sqrt(pi))

      }
      return(val2_i)
    }

    val = rep(NA,N)
    for (i in 1:N) {
      val[i] = cluster_i(yx[[i]])
    }

    res = -mean(val)

    return(res)
  }
  res = nlminb(start,Qf,lower = c(rep(0,2),rep(-Inf,dx)))$par
  return(res)
}


getMLE_wht_Logit <- function(yxsub, pisub, start){
  dx = 11
  rule10 = gaussHermiteData(10)
  gh <- function(fun){
    a = fun(rule10$x[1]) * rule10$w[1]
    for (j in 2:10) {
      a = a + fun(rule10$x[j]) * rule10$w[j]
    }
    return(a)
  }

  Qf <- function(para){
    para1 = para[1]
    para2 = para[2]
    para3 = para[-(1:2)]

    cluster_i <- function(zi){
      if(length(unlist(zi))==(dx+1)){
        ni = 1
      }
      if(length(unlist(zi))>(dx+1)){
        ni = length(zi)
      }

      if(ni==1){

        g <- function(s){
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
        val_i = log(gh(g)/sqrt(pi))
      }
      if(ni>1){
        g <- function(s){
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

        val_i = log(gh(g)/sqrt(pi))

      }
      return(val_i)
    }

    s = length(pisub)
    val = rep(NA,s)
    for (i in 1:s) {
      val[i] = cluster_i(yxsub[[i]])
    }

    res = -sum((1/(N*pisub))*val)

    return(res)
  }

  res1 = nlminb(start,Qf,lower = c(rep(0,2),rep(-Inf,dx)))$par
  return(res1)
}

getGMM_rMAS_apph_wht_Logit <- function(yxsub, yxall, pisub, id, para_init, xi){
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

  psi_sigma_t = sum((1/(N*pisub))*val[,1])
  psi_sigma_s = sum((1/(N*pisub))*val[,2])
  psi_beta = colSums((1/(N*pisub))*val[,3:(dx+2)])

  psi_sub = val[,1:(dx+2)]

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
  hxy <- t(sapply(yxall, cluster_i_h))

  dh = dim(hxy)[2]
  mu_hat = colMeans(hxy)
  hxy_uni = hxy[id,]

  phi_sub = hxy_uni - matrix(rep(mu_hat,r),r,dh,byrow = T)

  U1_tilde = c(psi_sigma_t,psi_sigma_s,psi_beta)
  U2_tilde = colSums((1/pisub)*phi_sub)/N
  U_tilde = c(U1_tilde,U2_tilde)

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

  val11t <- sapply(yxsub, cluster_i_G11t)
  G1_11t_tilde = sum((1/pisub)*((val11t*val1_denot-val1_numet^2)/(val1_denot^2)))/N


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

  val11s <- sapply(yxsub, cluster_i_G11s)
  G1_11s_tilde = sum((1/pisub)*((val11s*val1_denot-val1_numes^2)/(val1_denot^2)))/N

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

  val1st <- sapply(yxsub, cluster_i_G1st)
  G1_1st_tilde = sum((1/pisub)*((val1st*val1_denot-val1_numes*val1_numet)/(val1_denot^2)))/N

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
    val12t[i,] = cluster_i_G12tb(yxsub[[i]])
  }
  #val12 = t(sapply(yxsub, cluster_i_G12tb))
  val2_numeb = val[,(dx+6):(dx+5+dx)]

  G1_12tb_tilde = colSums((1/pisub)*((val1_denot*val12t-val1_numet*val2_numeb)/(val1_denot^2)))/N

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

  val12s = t(sapply(yxsub, cluster_i_G12sb))
  val2_numeb = val[,(dx+6):(dx+5+dx)]

  G1_12sb_tilde = colSums((1/pisub)*((val1_denot*val12s-val1_numes*val2_numeb)/(val1_denot^2)))/N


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
  val22 = array(sapply(yxsub, cluster_i_Gbb),c(dx,dx,sum(id)))


  G1_22_tilde = matrix(NA,dx,dx)
  for (d1 in 1:(dx)) {
    for (d2 in 1:(dx)) {
      G1_22_tilde[d1,d2] = sum((1/pisub)*(val1_denot*val22[d1,d2,]-val2_numeb[,d1]*val2_numeb[,d2])/(val1_denot^2))/N
    }
  }

  G1_tilde = rbind(cbind(G1_11t_tilde,G1_1st_tilde,t(G1_12tb_tilde)),
                   cbind(G1_1st_tilde,G1_11s_tilde,t(G1_12sb_tilde)),
                   cbind(G1_12tb_tilde,G1_12sb_tilde,G1_22_tilde))
  Omega12_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*psi_sub)%*%phi_sub
  Omega22_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*phi_sub)%*%phi_sub

  res = para_init - ginv(-G1_tilde)%*%Omega12_tilde%*%ginv(Omega22_tilde)%*%(colSums((1/pisub)*phi_sub)/N)

  return(res)
}


getGMM_rMAS_xy_wht_Logit <- function(yxsub, yxall, pisub, id, para_init){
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

  psi_sigma_t = sum((1/(N*pisub))*val[,1])
  psi_sigma_s = sum((1/(N*pisub))*val[,2])
  psi_beta = colSums((1/(N*pisub))*val[,3:(dx+2)])

  psi_sub = val[,1:(dx+2)]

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

  hxy <- t(sapply(yxall, cluster_i_h))

  dh = dim(hxy)[2]
  mu_hat = colMeans(hxy)
  hxy_uni = hxy[id,]

  phi_sub = hxy_uni - matrix(rep(mu_hat,r),r,dh,byrow = T)

  U1_tilde = c(psi_sigma_t,psi_sigma_s,psi_beta)
  U2_tilde = colSums((1/pisub)*phi_sub)/N
  U_tilde = c(U1_tilde,U2_tilde)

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

  val11t <- sapply(yxsub, cluster_i_G11t)
  G1_11t_tilde = sum((1/pisub)*((val11t*val1_denot-val1_numet^2)/(val1_denot^2)))/N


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

  val11s <- sapply(yxsub, cluster_i_G11s)
  G1_11s_tilde = sum((1/pisub)*((val11s*val1_denot-val1_numes^2)/(val1_denot^2)))/N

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

  val1st <- sapply(yxsub, cluster_i_G1st)
  G1_1st_tilde = sum((1/pisub)*((val1st*val1_denot-val1_numes*val1_numet)/(val1_denot^2)))/N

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
    val12t[i,] = cluster_i_G12tb(yxsub[[i]])
  }
  #val12 = t(sapply(yxsub, cluster_i_G12tb))
  val2_numeb = val[,(dx+6):(dx+5+dx)]

  G1_12tb_tilde = colSums((1/pisub)*((val1_denot*val12t-val1_numet*val2_numeb)/(val1_denot^2)))/N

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

  val12s = t(sapply(yxsub, cluster_i_G12sb))
  val2_numeb = val[,(dx+6):(dx+5+dx)]

  G1_12sb_tilde = colSums((1/pisub)*((val1_denot*val12s-val1_numes*val2_numeb)/(val1_denot^2)))/N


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
  val22 = array(sapply(yxsub, cluster_i_Gbb),c(dx,dx,sum(id)))


  G1_22_tilde = matrix(NA,dx,dx)
  for (d1 in 1:(dx)) {
    for (d2 in 1:(dx)) {
      G1_22_tilde[d1,d2] = sum((1/pisub)*(val1_denot*val22[d1,d2,]-val2_numeb[,d1]*val2_numeb[,d2])/(val1_denot^2))/N
      if(sum(is.na(G1_22_tilde[d1,d2]))>0){
        print(c(d1,d2))
      }
    }
  }

  G1_tilde = rbind(cbind(G1_11t_tilde,G1_1st_tilde,t(G1_12tb_tilde)),
                   cbind(G1_1st_tilde,G1_11s_tilde,t(G1_12sb_tilde)),
                   cbind(G1_12tb_tilde,G1_12sb_tilde,G1_22_tilde))
  Omega12_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*psi_sub)%*%phi_sub
  Omega22_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*phi_sub)%*%phi_sub

  # # Replace too small eigenvalues by zero
  # PCA1 = eigen(G1_tilde)
  # PCA1_val = PCA1$value
  # abs_PCA1_val = abs(PCA1_val)
  # for (l in 1:length(PCA1_val)) {
  #   if(abs_PCA1_val[l] <= 0.05*max(abs_PCA1_val)){
  #     PCA1_val[l] = sign(PCA1_val[l])*min(abs_PCA1_val[abs_PCA1_val >= 0.05*max(abs_PCA1_val)])
  #   }
  # }
  # G1_tilde <- PCA1$vector %*% diag(PCA1_val) %*% t(PCA1$vector)
  #
  # PCA = eigen(Omega22_tilde)
  # PCA$value[PCA$value <= 0.05*max(PCA$value)] = min(PCA$value[PCA$value >= 0.05*max(PCA$value)])
  # Omega22_tilde <- PCA$vector %*% diag(PCA$value) %*% t(PCA$vector)

  res = para_init - ginv(-G1_tilde)%*%Omega12_tilde%*%ginv(Omega22_tilde)%*%(colSums((1/pisub)*phi_sub)/N)

  return(res)
}



# abn_rmv <- function(x){
#   upper <- quantile(x, 0.75)
#   lower <- quantile(x,0.25)
#   x[(x <= upper + 1.5*(upper - lower)) & (x >= lower - 1.5*(upper - lower))]
# }
#
# nij_fun <- function(zi){
#   if(length(unlist(zi))==(dx+1)){
#     ni = 1
#   }
#   if(length(unlist(zi))>(dx+1)){
#     ni = length(zi)
#   }
#
#
#   nij_length = rep(NA,ni)
#
#   if(ni==1){
#     if(length(zi[[1]])<=(dx+1)){
#       zij = t(zi)
#       yij = zij[,1]
#     }
#     if(length(zi[[1]])>(dx+1)){
#       zij = zi[[1]]
#       yij = zij[,1]
#     }
#
#     nij = length(yij)
#
#     nij_length = nij
#   }
#
#   if(ni>1){
#
#     for (j in 1:ni) {
#       zij = zi[[j]]
#       if(length(zij)<=(dx+1)){
#         zij = t(zij)
#         yij = zij[,1]
#       }
#       if(length(zij)>(dx+1)){
#         yij = zij[,1]
#       }
#
#       nij = length(yij)
#       nij_length[j] = nij
#     }
#   }
#
#   return(nij_length)
# }
#
# l_nij = unlist(lapply(YX,nij_fun))
#
# l_nij
#
#
# nij_fun <- function(zi){
#   if(length(unlist(zi))==(dx+1)){
#     ni = 1
#   }
#   if(length(unlist(zi))>(dx+1)){
#     ni = length(zi)
#   }
#
#
#   if(ni==1){
#     if(length(zi[[1]])<=(dx+1)){
#       zij = t(zi)
#       yij = zij[,1]
#     }
#     if(length(zi[[1]])>(dx+1)){
#       zij = zi[[1]]
#       yij = zij[,1]
#     }
#
#     nij = length(yij)
#
#     nij_length = nij
#   }
#
#   if(ni>1){
#     nij_length = 0
#     for (j in 1:ni) {
#       zij = zi[[j]]
#       if(length(zij)<=(dx+1)){
#         zij = t(zij)
#         yij = zij[,1]
#       }
#       if(length(zij)>(dx+1)){
#         yij = zij[,1]
#       }
#
#       nij = length(yij)
#       nij_length = nij_length + nij
#     }
#   }
#
#   return(nij_length)
# }
#
# l_nij = unlist(lapply(YX,nij_fun))
#
# l_nij
