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
  glm(y ~ .,
      maxit = 5,family = binomial(link = "logit"),
      data = df,
      weights = 1/(N*pisub))$coefficients
}
# ===================== Coreset in [Munteanu,NIPS,2018] =====================

cw_sketch <- function(X, k, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  n <- nrow(X)
  
  # 1) 随机桶 & 符号
  h <- sample.int(k, n, replace = TRUE)           # 每行映射到哪个桶
  s <- sample(c(-1L, 1L), n, replace = TRUE)      # ±1 号
  grp <- factor(h, levels = seq_len(k))           # 固定 levels，保证返回 k 行
  
  # 2) 按桶聚合：等价于 S %*% X，但更快更省内存
  Xk <- rowsum(X * s, group = grp)
  Xk <- as.matrix(Xk)                              # 确保是普通矩阵
  
  Xk
}


# Ceiling to the power of 2: Take the ceiling of si/wi to the nearest 2^k, then multiply it back by wi.
.round_to_power2 <- function(s_over_w, w) {
  # 处理数值安全：非正值抬到最小正数
  s_over_w_fix <- pmax(s_over_w, .Machine$double.eps)
  pow <- ceiling(log2(s_over_w_fix))
  2^pow * w
}


# Exact：DwX = QR 

coreset_exact_qr <- function(X, w, m, y = NULL) {
  n <- nrow(X); d <- ncol(X)
  if (length(w) != n) stop("length(w) must equal nrow(X)")
  
  # DwX = QR，where D = diag(w)
  Dhalf <- pmax(w, 0)
  DwX <- X * Dhalf  
  qr_res <- qr(DwX)
  Q <- qr.Q(qr_res)  # n x r（r<=d）
  # ：||Q_i||_2
  qnorm2 <- sqrt(rowSums(Q^2))
  
  # s_i = ||Q_i||_2 + w_i / W
  W <- sum(w)
  s_raw <- qnorm2 + w / W
  
  s_round <- .round_to_power2(s_raw / pmax(w, .Machine$double.eps), w)
  S <- sum(s_round)
  p <- s_round / S
  
  idx <- sample(1:n, m, replace = FALSE, prob = p)#.weighted_reservoir(s_round, k)
  
  p_out <- p[idx]
  
  list(idx = idx, p_out = p_out)
}

# Streaming/Sketch Path (Two-pass Scan + JL)

# Description:
# Pass 1: Construct a reduced subset from X to perform QR, obtaining R (sparse/CountSketch/SRHT can be used to replace this subset sampling)
# Pass 2: Generate the JL matrix G, calculate the approximate row norm of X %*% (R^{-1} G) as ||Q_i||^2
#         Then perform power-of-two rounding based on s_i

coreset_streaming_jl <- function(X, w, m, y = NULL, jl_dim = NULL, sketch_size = NULL) {
  n <- nrow(X); d <- ncol(X)
  if (length(w) != n) stop("length(w) must equal nrow(X)")
  
  # sketch_size = O(d^2)，jl_dim = O(log n)
  if (is.null(sketch_size)) sketch_size <- ceiling(10 * d^2)
  sketch_size <- min(sketch_size, n)  
  if (is.null(jl_dim)) jl_dim <- max(8L, ceiling(log(n + 1))) 
  
  # -------- Pass 1: sketch & QR (Here, subsampling approximation is used instead of CountSketch/SRHT; if necessary, it can be replaced) --------
  # If you want to be consistent with the paper, you can replace this step with CountSketch/SRHT, and then perform QR on S X
  
  X_sketch <- cw_sketch(X, sketch_size)
  qr_res <- qr(X_sketch)
  R <- qr.R(qr_res)  # d x d（or d x r）
  
  # -------- JL transform：G ~ N(0, 1/jl_dim) --------
  G <- matrix(rnorm(d * jl_dim, mean = 0, sd = 1 / sqrt(jl_dim)), nrow = d, ncol = jl_dim)
  
  # Z = R^{-1} G
  R_inv_G <- backsolve(R, G) #qr.solve(R, G)  # d x jl_dim
  
  # -------- Pass 2: approximate ||Q_i||^2 via U_i^2 = || X_i (R^{-1}G) ||^2 --------
  X_proj <- X %*% R_inv_G        # n x jl_dim
  u_sq   <- sqrt(rowSums(X_proj^2))    # approximate ||Q_i||^2
  
  # s_i = u_sq + w_i / W
  W <- sum(w)
  s_raw <- u_sq + w/W
  
  s_round <- .round_to_power2(s_raw / pmax(w, .Machine$double.eps), w)
  S <- sum(s_round)
  p <- s_round / S
  
  idx <- sample(1:n, m, replace = FALSE, prob = p)#.weighted_reservoir(s_round, k)
  
  p_out <- p[idx]
  
  list(idx = idx, p_out = p_out)
}

build_coreset <- function(X, w, m, y = NULL,
                          method = c("streaming_jl", "exact_qr"),
                          jl_dim = NULL, sketch_size = NULL) {
  method <- match.arg(method)
  if (method == "exact_qr") {
    coreset_exact_qr(X, w, m, y = y)
  } else {
    coreset_streaming_jl(X, w, m, y = y, jl_dim = jl_dim, sketch_size = sketch_size)
  }
}



#################### MAS ##############################

getGMM_mMAS_opth_wht_Logit <- function(xsub, x, ysub, y, pisub, id, para_plt){
  # Theorem 3.5 in [Newey,1994]
  r_uni = length(ysub)
  hxy = as.vector(y-1+1/(1+exp(x%*%para_plt)))*x
  dh = dim(hxy)[2]
  mu_hat = colMeans(hxy)
  psi_sub = hxy[id,]
  
  U1_tilde = colSums((1/(N*pisub))*psi_sub)
  U2_tilde = -sum(1/(N*pisub))*mu_hat
  U_tilde = c(U1_tilde,U2_tilde)
  
  A1 = -t(as.vector(1/pisub)*psi_sub)%*%(psi_sub)/N
  G_tilde = rbind(A1, -A1)
  # [Newey,1994,p2150]
  
  Omega11_tilde = (n/N/N)*t(as.vector(1/pisub/pisub)*psi_sub)%*%(psi_sub)
  Omega12_tilde = -(n/N/N)*t(as.vector(1/pisub)*psi_sub)%*%(psi_sub) - (n/N)*(colSums(as.vector((1/pisub-1)/pisub)*psi_sub)/N)%*%t(mu_hat)
  Omega22_tilde = (n/N)*t(as.vector(1/pisub)*psi_sub)%*%psi_sub/N + (n/N)*(sum(1/pisub-1)/N)*mu_hat%*%t(mu_hat)
  Omega_tilde = rbind(cbind(Omega11_tilde,Omega12_tilde),cbind(t(Omega12_tilde),Omega22_tilde))
  
  J = t(G_tilde)%*%ginv(Omega_tilde)%*%U_tilde
  res = para_plt-t(ginv(t(G_tilde)%*%ginv(Omega_tilde)%*%G_tilde)%*%J)
  
  return(as.vector(res))
}

getGMM_mMAS_xy_wht_Logit <- function(xsub, x, ysub, y, pisub, id, para_plt){
  # Theorem 3.5 in [Newey,1994]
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
  
  J = t(G_tilde)%*%ginv(Omega_tilde)%*%U_tilde
  res = para_plt-t(ginv(t(G_tilde)%*%ginv(Omega_tilde)%*%G_tilde)%*%J)
  
  return(as.vector(res))
}


getGMM_rMAS_opth_wht_Logit <- function(xsub, x, ysub, y, pisub, id, para_plt){
  # Theorem 3.5 in [Newey,1994]
  
  r_uni = length(ysub)
  hxy = as.vector(y-1+1/(1+exp(x%*%para_plt)))*x
  mu_hat = colMeans(hxy)
  psi_sub = hxy[id,]  
  phi_sub = psi_sub - matrix(rep(mu_hat,r_uni),r_uni,dx,byrow = T)
  
  G1_tilde = -(t(as.vector((1/pisub)*(exp(xsub%*%para_plt)/((1+exp(xsub%*%para_plt))^2)))*xsub)%*%xsub)/N
  
  Omega12_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*psi_sub)%*%phi_sub
  Omega22_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*phi_sub)%*%phi_sub
  
  # J = t(G_tilde)%*%ginv(Omega_tilde)%*%U_tilde
  res = para_plt + ginv(G1_tilde)%*%Omega12_tilde%*%ginv(Omega22_tilde)%*%(-(sum(1/pisub)/N)*mu_hat)
  
  return(as.vector(res))
}


getGMM_rMAS_xy_wht_Logit <- function(xsub, x, ysub, y, pisub, id, para_plt){
  # Theorem 3.5 in [Newey,1994]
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
  G2_tilde = matrix(0,dh,dx)
  G_tilde = rbind(G1_tilde, G2_tilde)
  # [Newey,1994,p2150]
  
  Omega12_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*psi_sub)%*%phi_sub
  Omega22_tilde = (n/N/N)*t(as.vector((1/pisub)*(1/pisub-1))*phi_sub)%*%phi_sub
  
  # J = t(G_tilde)%*%ginv(Omega_tilde)%*%U_tilde
  res = para_plt - ginv(-G1_tilde)%*%Omega12_tilde%*%ginv(Omega22_tilde)%*%(colSums((1/pisub)*phi_sub)/N)
  
  return(as.vector(res))
}
