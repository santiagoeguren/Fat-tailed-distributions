
#-------------------------------------------------------------------------------
#library
#-------------------------------------------------------------------------------


#-------------------------------------------------------------------------------
#functions
#-------------------------------------------------------------------------------


#-------------------------------------------------------------------------------
#inverse burr W


rinvburr <- function(n, c, k){
  
  u=runif(n)
  
  ((u)^(-1/k) - 1)^(-1/c)
  
}    



#-------------------------------------------------------------------------------
#densidad inverse burr



dinvburr<-function(x, c, k) {
  d <- c * k * x^(-c - 1) / (1 + x^(-c))^(k + 1)
  d[x <= 0] <- 0
  return(d)
}


#-------------------------------------------------------------------------------
#densidad mvnm1

#'
#'#ojo que es montecarlo
#'


dmvnmib<-function(x, er, lambda, omega, c, k, nMC = 5000) {
  
  
  
   w <- rinvburr(nMC, c, k)        
   dens <- sapply(x, function(xi) {
    
    mean(dnorm(xi, mean = er + lambda * w, sd = sqrt(omega * w)))

      })
  
  return(dens)
  
}



#-------------------------------------------------------------------------------
#estimation ECM


fitmvnmib1<-function(X, init = NULL, maxiter = 150, tol = 1e-6,
                    grid_len = 200, w_min_q = 1e-6, w_max_q = 0.999) {
  X <- as.numeric(X)
  n <- length(X)
  
  # init
  if (is.null(init)) {
    mu <- mean(X)
    beta <- 0
    sigma2 <- var(X)
    cpar <- 2; kpar <- 1
  } else {
    mu <- init$mu; beta <- init$beta; sigma2 <- init$sigma2
    cpar <- init$c; kpar <- init$k
  }
  
  ll_hist <- numeric(maxiter)
  
  # grilla en W
  prior_samp <- rinvburr(50000, cpar, kpar)
  w_lo <- max(1e-8, quantile(prior_samp, probs = w_min_q))
  w_hi <- quantile(prior_samp, probs = w_max_q)
  logw_grid <- seq(log(w_lo), log(w_hi), length.out = grid_len)
  w_grid <- exp(logw_grid)
  dw <- diff(w_grid); dw <- c(dw, tail(dw,1))
  
  for (iter in 1:maxiter) {
    # precálculo de densidades normales
    norm_mat <- matrix(0, nrow = n, ncol = grid_len)
    for (j in seq_len(grid_len)) {
      wj <- w_grid[j]
      mean_j <- mu + beta * wj
      sd_j <- sqrt(sigma2 * wj)
      norm_mat[, j] <- dnorm(X, mean = mean_j, sd = sd_j)
    }
    
    # log-verosimilitud marginal aprox
    neg_marginal_ll <- function(par) {
      cc <- par[1]; kk <- par[2]
      if (any(par <= 0) || any(!is.finite(par))) return(1e20)
      prior_vals <-dinvburr(w_grid, cc, kk)
      prior_vals[prior_vals < 1e-300] <- 1e-300
      weight_vec <- prior_vals * dw
      marg <- as.numeric(norm_mat %*% weight_vec)
      if (any(marg <= 0)) return(1e12)
      -sum(log(marg))
    }
    
    # E-step
    prior_curr <- dinvburr(w_grid, cpar, kpar)
    dens_post_unnorm <- t(t(norm_mat) * (prior_curr * dw))
    row_sums <- rowSums(dens_post_unnorm)
    row_sums[row_sums <= 0] <- 1e-300
    post_w <- dens_post_unnorm / row_sums
    E_w <- as.numeric(post_w %*% w_grid)
    E_1overw <- as.numeric(post_w %*% (1 / w_grid))
    
    # M-step mu, beta
    S1 <- sum(E_1overw)
    Sw <- sum(E_w)
    Sx1 <- sum(X * E_1overw)
    Sx <- sum(X)
    Mmat <- matrix(c(S1, n, n, Sw), nrow = 2, byrow = TRUE)
    rhs <- c(Sx1, Sx)
    sol <- solve(Mmat, rhs)
    mu_new <- sol[1]
    beta_new <- sol[2]
    
    # M-step sigma^2
    Sigma_sum <- 0
    for (i in 1:n) {
      xi_mu <- X[i] - mu_new
      term <- E_1overw[i] * (xi_mu^2) -
        2 * xi_mu * beta_new +
        E_w[i] * (beta_new^2)
      Sigma_sum <- Sigma_sum + term
    }
    sigma2_new <- max(Sigma_sum / n, 1e-8)
    
    # ECME: optimizar c,k
    opt <- tryCatch(
      optim(c(cpar, kpar), neg_marginal_ll, method = "L-BFGS-B",
            lower = c(1e-6, 1e-6), control = list(maxit = 300)),
      error = function(e) NULL
    )
    if (!is.null(opt) && opt$convergence == 0) {
      cpar <- opt$par[1]; kpar <- opt$par[2]
    }
    
    # log-lik marginal
    prior_curr <- dinvburr(w_grid, cpar, kpar)
    marg_now <- as.numeric(norm_mat %*% (prior_curr * dw))
    ll_hist[iter] <- sum(log(marg_now + 1e-300))
    
    if (iter > 1 && abs(ll_hist[iter] - ll_hist[iter-1]) < tol) {
      ll_hist <- ll_hist[1:iter]; break
    }
    
    mu <- mu_new; beta <- beta_new; sigma2 <- sigma2_new
  }
  
  list(er = mu, lambda = beta, omega = sigma2,
       c = cpar, k = kpar,
       loglik = ll_hist, E_w = E_w, E_1overw = E_1overw)
}


#-------------------------------------------------------------------------------
#Aplicacion
#-------------------------------------------------------------------------------



#-------------------------------------------------------------------------------
#model parameter

er<-0
lambda<-2
omega<-4
k<-3
c<-3


#-------------------------------------------------------------------------------
#random Sample

n<-100000

w<-rinvburr(n,c,k)

z<-rnorm(n,0,sqrt(omega))


x<-er+lambda*w+sqrt(w)*z


hist(x,breaks = 200,probability = T)




#-------------------------------------------------------------------------------
#estimacion


fit_uni<-fitmvnmib1(x, maxiter = 50, grid_len = 150)
print(fit_uni[c("er","lambda","omega","c","k")])
plot(fit_uni$loglik, type="l", main="Convergencia EM-ECME Inverse Burr (univariado)")


#-------------------------------------------------------------------------------
#histograma




# Ejemplo


xgrid <- seq(-5,30 , length.out = 200)
dens_est <- dmvnmib(xgrid, er, lambda, omega, c, k)
hist(x,breaks = 400,probability = T)
lines(xgrid ,dens_est , col = "blue", lwd = 2)







































er<-0
lambda<-2
k<-3
c<-3
omega<-4
nMC = 10


w <- rinvburr(nMC, c, k)   








dmvnmib<-function(x, er, lambda, omega, c, k, nMC = 5000) {
  
  
  
  w <- rinvburr(nMC, c, k)   
  
  
  
  dens <- sapply(x, function(xi) {
    
    mean(dnorm(xi, mean = er + lambda * w, sd = sqrt(omega * w)))
    
  })
  
  return(dens)
  
}



my_vector <- c(1, 2, 3, 4)
squared_values <- sapply(my_vector, function(x) x^2)
print(squared_values)











#-------------------------------------------------------------------------------
#Codigos iniciales
#-------------------------------------------------------------------------------




# EM para MNVM con W ~ Inverse-Burr (p = 2)
# Requisitos: install.packages(c("actuar","mvtnorm"))
library(actuar)   # dinvburr, rinvburr
library(mvtnorm)  # dmvnorm



# -------- Inverse Burr utils --------
rinvburr_custom <- function(n, c, k) {
  u <- runif(n)
  ((u)^(-1/k) - 1)^(-1/c)
}





dinvburr_custom <- function(x, c, k) {
  d <- c * k * x^(-c - 1) / (1 + x^(-c))^(k + 1)
  d[x <= 0] <- 0
  return(d)
}

# -------- EM-ECME para MNVM (p=1, univariado) --------
fit_mvm_invburr_univar <- function(X, init = NULL, maxiter = 150, tol = 1e-6,
                                   grid_len = 200, w_min_q = 1e-6, w_max_q = 0.999) {
  X <- as.numeric(X)
  n <- length(X)
  
  # init
  if (is.null(init)) {
    mu <- mean(X)
    beta <- 0
    sigma2 <- var(X)
    cpar <- 2; kpar <- 1
  } else {
    mu <- init$mu; beta <- init$beta; sigma2 <- init$sigma2
    cpar <- init$c; kpar <- init$k
  }
  
  ll_hist <- numeric(maxiter)
  
  # grilla en W
  prior_samp <- rinvburr_custom(20000, cpar, kpar)
  w_lo <- max(1e-8, quantile(prior_samp, probs = w_min_q))
  w_hi <- quantile(prior_samp, probs = w_max_q)
  logw_grid <- seq(log(w_lo), log(w_hi), length.out = grid_len)
  w_grid <- exp(logw_grid)
  dw <- diff(w_grid); dw <- c(dw, tail(dw,1))
  
  for (iter in 1:maxiter) {
    # precálculo de densidades normales
    norm_mat <- matrix(0, nrow = n, ncol = grid_len)
    for (j in seq_len(grid_len)) {
      wj <- w_grid[j]
      mean_j <- mu + beta * wj
      sd_j <- sqrt(sigma2 * wj)
      norm_mat[, j] <- dnorm(X, mean = mean_j, sd = sd_j)
    }
    
    # log-verosimilitud marginal aprox
    neg_marginal_ll <- function(par) {
      cc <- par[1]; kk <- par[2]
      if (any(par <= 0) || any(!is.finite(par))) return(1e20)
      prior_vals <- dinvburr_custom(w_grid, cc, kk)
      prior_vals[prior_vals < 1e-300] <- 1e-300
      weight_vec <- prior_vals * dw
      marg <- as.numeric(norm_mat %*% weight_vec)
      if (any(marg <= 0)) return(1e12)
      -sum(log(marg))
    }
    
    # E-step
    prior_curr <- dinvburr_custom(w_grid, cpar, kpar)
    dens_post_unnorm <- t(t(norm_mat) * (prior_curr * dw))
    row_sums <- rowSums(dens_post_unnorm)
    row_sums[row_sums <= 0] <- 1e-300
    post_w <- dens_post_unnorm / row_sums
    E_w <- as.numeric(post_w %*% w_grid)
    E_1overw <- as.numeric(post_w %*% (1 / w_grid))
    
    # M-step mu, beta
    S1 <- sum(E_1overw)
    Sw <- sum(E_w)
    Sx1 <- sum(X * E_1overw)
    Sx <- sum(X)
    Mmat <- matrix(c(S1, n, n, Sw), nrow = 2, byrow = TRUE)
    rhs <- c(Sx1, Sx)
    sol <- solve(Mmat, rhs)
    mu_new <- sol[1]
    beta_new <- sol[2]
    
    # M-step sigma^2
    Sigma_sum <- 0
    for (i in 1:n) {
      xi_mu <- X[i] - mu_new
      term <- E_1overw[i] * (xi_mu^2) -
        2 * xi_mu * beta_new +
        E_w[i] * (beta_new^2)
      Sigma_sum <- Sigma_sum + term
    }
    sigma2_new <- max(Sigma_sum / n, 1e-8)
    
    # ECME: optimizar c,k
    opt <- tryCatch(
      optim(c(cpar, kpar), neg_marginal_ll, method = "L-BFGS-B",
            lower = c(1e-6, 1e-6), control = list(maxit = 300)),
      error = function(e) NULL
    )
    if (!is.null(opt) && opt$convergence == 0) {
      cpar <- opt$par[1]; kpar <- opt$par[2]
    }
    
    # log-lik marginal
    prior_curr <- dinvburr_custom(w_grid, cpar, kpar)
    marg_now <- as.numeric(norm_mat %*% (prior_curr * dw))
    ll_hist[iter] <- sum(log(marg_now + 1e-300))
    
    if (iter > 1 && abs(ll_hist[iter] - ll_hist[iter-1]) < tol) {
      ll_hist <- ll_hist[1:iter]; break
    }
    
    mu <- mu_new; beta <- beta_new; sigma2 <- sigma2_new
  }
  
  list(mu = mu, beta = beta, sigma2 = sigma2,
       c = cpar, k = kpar,
       loglik = ll_hist, E_w = E_w, E_1overw = E_1overw)
}

# ------------------ EJEMPLO ------------------
set.seed(123)
n <- 400
mu0 <- 0; beta0 <- 0.5; sigma20 <- 1.2
c0 <- 2.5; k0 <- 1.8
W <- rinvburr_custom(n, c0, k0)
Z <- rnorm(n, 0, sqrt(sigma20))
Xsim <- mu0 + beta0 * W + sqrt(W) * Z

fit_uni <- fit_mvm_invburr_univar(Xsim, maxiter = 50, grid_len = 150)
print(fit_uni[c("mu","beta","sigma2","c","k")])
plot(fit_uni$loglik, type="l", main="Convergencia EM-ECME Inverse Burr (univariado)")










d_mvm_invburr <- function(x, mu, beta, sigma2, c, k, nMC = 5000) {
  # Monte Carlo: aproximar integral
  w <- rinvburr_custom(nMC, c, k)
  dens <- sapply(x, function(xi) {
    mean(dnorm(xi, mean = mu + beta * w, sd = sqrt(sigma2 * w)))
  })
  return(dens)
}

# Ejemplo
xgrid <- seq(-5, 5, length.out = 200)
dens_est <- d_mvm_invburr(xgrid, mu=0, beta=0.5, sigma2=1, c=2, k=2)
plot(xgrid, dens_est, type="l", main="Densidad MNVM–Inverse Burr")













