

# EM para MNVM con W ~ Inverse-Burr (p = 2)
# Requisitos: install.packages(c("actuar","mvtnorm"))
library(actuar)   # dinvburr, rinvburr
library(mvtnorm)  # dmvnorm











# -------- Inverse Burr utils (con parametrización c,k) --------
rinvburr_custom <- function(n, c, k) {
  u <- runif(n)
  ((u)^(-1/k) - 1)^(-1/c)
}

dinvburr_custom <- function(x, c, k) {
  # densidad de la Inverse Burr (x>0)
  d <- c * k * x^(-c - 1) / (1 + x^(-c))^(k + 1)
  d[x <= 0] <- 0
  return(d)
}

# -------- EM-ECME para MNVM con W ~ Inverse Burr(c,k) --------
fit_mvm_invburr_mv2_ecme_custom <- function(X, init = NULL, maxiter = 150, tol = 1e-6,
                                            grid_len = 200, w_min_q = 1e-6, w_max_q = 0.999) {
  X <- as.matrix(X)
  n <- nrow(X); p <- ncol(X)
  if (p != 2) stop("Sólo implementado para p=2.")
  
  # init
  if (is.null(init)) {
    mu <- colMeans(X)
    beta <- rep(0, p)
    Sigma <- cov(X)
    cpar <- 2; kpar <- 1
  } else {
    mu <- init$mu; beta <- init$beta; Sigma <- init$Sigma
    cpar <- init$c; kpar <- init$k
  }
  
  makePD <- function(S) {
    ev <- eigen(S, symmetric = TRUE)
    ev$val[ev$val < 1e-8] <- 1e-8
    ev$vec %*% diag(ev$val) %*% t(ev$vec)
  }
  Sigma <- makePD(Sigma)
  
  ll_hist <- numeric(maxiter)
  
  # grilla en W
  prior_samp <- rinvburr_custom(20000, cpar, kpar)
  w_lo <- max(1e-8, quantile(prior_samp, probs = w_min_q))
  w_hi <- quantile(prior_samp, probs = w_max_q)
  logw_grid <- seq(log(w_lo), log(w_hi), length.out = grid_len)
  w_grid <- exp(logw_grid)
  dw <- diff(w_grid); dw <- c(dw, tail(dw,1))
  
  for (iter in 1:maxiter) {
    # precálculo norm_mat
    norm_mat <- matrix(0, nrow = n, ncol = grid_len)
    for (j in seq_len(grid_len)) {
      wj <- w_grid[j]
      mean_j <- mu + beta * wj
      cov_j <- makePD(Sigma * wj)
      norm_mat[, j] <- dmvnorm(X, mean = mean_j, sigma = cov_j)
    }
    
    # Función de log-verosimilitud marginal aprox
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
    
    # M-step mu,beta
    S1 <- sum(E_1overw); Sw <- sum(E_w)
    Sx1 <- colSums(X * E_1overw)
    Sx <- colSums(X)
    Mmat <- matrix(c(S1, n, n, Sw), nrow = 2, byrow = TRUE)
    rhs_mat <- rbind(Sx1, Sx)
    sol <- solve(Mmat, rhs_mat)
    mu_new <- as.numeric(sol[1, ])
    beta_new <- as.numeric(sol[2, ])
    
    # M-step Sigma
    mu_mat <- matrix(mu_new, nrow = n, ncol = p, byrow = TRUE)
    diffs <- X - mu_mat
    Sigma_sum <- matrix(0, nrow = p, ncol = p)
    for (i in 1:n) {
      xi_mu <- matrix(diffs[i, ], ncol = 1)
      term <- E_1overw[i] * (xi_mu %*% t(xi_mu)) -
        (xi_mu %*% t(beta_new)) -
        (matrix(beta_new, ncol = 1) %*% t(xi_mu)) +
        E_w[i] * (matrix(beta_new, ncol = 1) %*% matrix(beta_new, nrow = 1))
      Sigma_sum <- Sigma_sum + term
    }
    Sigma_new <- makePD(Sigma_sum / n)
    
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
    
    mu <- mu_new; beta <- beta_new; Sigma <- Sigma_new
  }
  
  list(mu = mu, beta = beta, Sigma = Sigma,
       c = cpar, k = kpar,
       loglik = ll_hist, E_w = E_w, E_1overw = E_1overw)
}

# ------------------ EJEMPLO ------------------




n <- 1000; p <- 2


mu0 <- c(1,1); beta0 <- c(0.5,-0.5); Sigma0 <- matrix(c(1,0.3,0.3,1),2,2)


c0 <- 2; k0 <- 2



B1=NULL
B2=NULL
C=NULL
K=NULL

ii=1

while (ii<=500) {
  
  
  
  W <- rinvburr_custom(n, c0, k0)
  
  Z <- matrix(rnorm(n*p), nrow = n, ncol = p) %*% chol(Sigma0)
  Xsim <- matrix(0, nrow = n, ncol = p)
  for (i in 1:n) Xsim[i, ] <- mu0 + beta0 * W[i] + sqrt(W[i]) * Z[i, ]
  
  fit_custom <- fit_mvm_invburr_mv2_ecme_custom(Xsim, maxiter = 80, grid_len = 150)
  print(fit_custom[c("mu","beta","Sigma","c","k")])
  plot(fit_custom$loglik, type="l", main="Convergencia EM-ECME Inverse Burr (c,k)")
  
  
  B1[ii]=fit_custom$beta[1]
  B2[ii]=fit_custom$beta[2]
  C[ii]=fit_custom$c
  K[ii]=fit_custom$k
  
  ii=ii+1
  
}

hist(B1)
mean(B1)
median(B1)

hist(B2)
mean(B2)
median(B2)


hist(C)
mean(C)
median(C)

hist(K)
mean(K)
median(K)



























































































fit_mvm_invburr_mv2 <- function(X, init = NULL, maxiter = 150, tol = 1e-6,
                                grid_len = 200, w_min_q = 1e-6, w_max_q = 0.999) {
  # X: n x p matrix (p = 2)
  X <- as.matrix(X)
  n <- nrow(X); p <- ncol(X)
  if (p != 2) stop("Esta función está pensada para p = 2.")
  
  # inicializaciones
  if (is.null(init)) {
    mu <- colMeans(X)                     # vector length 2
    beta <- rep(0, p)
    Sigma <- cov(X)
    # initial inv-burr params
    alpha <- 2; tau <- 1; theta <- 1
  } else {
    mu <- init$mu; beta <- init$beta; Sigma <- init$Sigma
    alpha <- init$alpha; tau <- init$tau; theta <- init$theta
  }
  
  # asegurar Sigma PD
  makePD <- function(S) {
    ev <- eigen(S, symmetric = TRUE)
    ev$val[ev$val < 1e-8] <- 1e-8
    S_pd <- ev$vec %*% diag(ev$val) %*% t(ev$vec)
    return(S_pd)
  }
  Sigma <- makePD(Sigma)
  
  ll_hist <- numeric(maxiter)
  
  # construir grid en w usando cuantiles de la prior (muestreo previo)
  prior_samp <- rinvburr(20000, shape1 = alpha, shape2 = tau, scale = theta)
  w_lo <- max(1e-8, quantile(prior_samp, probs = w_min_q))
  w_hi <- quantile(prior_samp, probs = w_max_q)
  logw_grid <- seq(log(w_lo), log(w_hi), length.out = grid_len)
  w_grid <- exp(logw_grid)
  dw <- diff(w_grid); dw <- c(dw, tail(dw,1))
  
  for (iter in 1:maxiter) {
    # --- E-step: calcular p(w|x) en la malla y sus expectativas ---
    # dens_prior en la malla
    dens_prior <- dinvburr(w_grid, shape1 = alpha, shape2 = tau, scale = theta)
    dens_prior[dens_prior < 1e-300] <- 1e-300
    
    # para cada w_j evaluamos dmvnorm para todos los X con mean = mu + beta * w_j
    # cov = w_j * Sigma
    # aprovechamos vectorización por columnas (grid)
    # dens_post_unnorm[i,j] = dmvnorm(X[i,], mean = mu + beta*w_j, sigma = w_j * Sigma) * dens_prior[j]
    # implementamos construyendo una matriz n x grid_len
    dens_post_unnorm <- matrix(0, nrow = n, ncol = grid_len)
    for (j in seq_len(grid_len)) {
      wj <- w_grid[j]
      mean_j <- mu + beta * wj
      cov_j <- Sigma * wj   # escala por wj
      # dmvnorm acepta matrix of observations
      dens_vals <- dmvnorm(X, mean = mean_j, sigma = cov_j, log = FALSE)
      dens_post_unnorm[, j] <- dens_vals * dens_prior[j] * dw[j]
    }
    # normalizar por filas para obtener aproximación a posterior * dw
    row_sums <- rowSums(dens_post_unnorm)
    row_sums[row_sums <= 0] <- 1e-300
    post_w <- dens_post_unnorm / row_sums   # n x grid_len
    
    # expectativas por observación
    E_w <- as.numeric(post_w %*% w_grid)        # n x 1
    E_1overw <- as.numeric(post_w %*% (1 / w_grid))
    # también E[log f_W] en la malla para el Q de W
    logpdf_w <- log(dens_prior)
    E_logpdfW <- as.numeric(post_w %*% logpdf_w)
    
    # --- M-step: actualizar mu (vector), beta (vector) ---
    # construiremos sumatorios escalars:
    S1 <- sum(E_1overw)   # escalar
    Sw <- sum(E_w)        # escalar
    Sx1 <- colSums(X * E_1overw)  # vector p
    Sx  <- colSums(X)             # vector p
    # sistema 2x2 (escalar) que vale para cada dimensión por separado:
    # [S1  n] [mu_d] = [Sx1_d]
    # [ n  Sw] [beta_d]   [Sx_d]
    Mmat <- matrix(c(S1, n, n, Sw), nrow = 2, byrow = TRUE)
    rhs_mat <- rbind(Sx1, Sx)  # 2 x p
    sol <- solve(Mmat, rhs_mat)  # 2 x p
    mu_new <- as.numeric(sol[1, ])
    beta_new <- as.numeric(sol[2, ])
    
    # --- M-step: actualizar Sigma (matriz 2x2) ---
    # formula: Sigma = (1/n) * sum_i [ a_i (x_i - mu)(x_i - mu)' - (x_i - mu) beta' - beta (x_i - mu)' + b_i beta beta' ]
    mu_mat <- matrix(mu_new, nrow = n, ncol = p, byrow = TRUE)
    beta_mat <- matrix(beta_new, nrow = n, ncol = p, byrow = TRUE)
    diffs <- X - mu_mat   # n x p
    Sigma_sum <- matrix(0, nrow = p, ncol = p)
    for (i in 1:n) {
      ai <- E_1overw[i]; bi <- E_w[i]
      xi_mu <- matrix(diffs[i, ], ncol = 1)
      term <- ai * (xi_mu %*% t(xi_mu)) -
        (xi_mu %*% matrix(beta_new, nrow = 1)) -
        (matrix(beta_new, ncol = 1) %*% t(xi_mu)) +
        bi * (matrix(beta_new, ncol = 1) %*% matrix(beta_new, nrow = 1))
      Sigma_sum <- Sigma_sum + term
    }
    Sigma_new <- Sigma_sum / n
    Sigma_new <- makePD(Sigma_new)
    
    # --- M-step para parametros de W (Inverse-Burr) ---
    negQ_w_par <- function(par) {
      a <- par[1]; b <- par[2]; th <- par[3]
      if (any(par <= 0)) return(1e20)
      lp <- dinvburr(w_grid, shape1 = a, shape2 = b, scale = th, log = TRUE)
      val <- - sum( rowSums(post_w * matrix(lp, nrow=n, ncol=grid_len, byrow=TRUE)) )
      return(val)
    }
    init_par <- c(alpha, tau, theta)
    opt <- tryCatch(
      optim(init_par, negQ_w_par, method = "L-BFGS-B", lower = c(1e-6,1e-6,1e-6),
            control = list(maxit = 500)),
      error = function(e) NULL
    )
    if (!is.null(opt) && opt$convergence == 0) {
      alpha <- opt$par[1]; tau <- opt$par[2]; theta <- opt$par[3]
    } else {
      warning("optim para params W no convergió en iter ", iter)
    }
    
    # --- log-lik marginal aproximada (sum log marg_i) ---
    # marg_i approximada por row_sums (ya es la integral numérica)
    ll_hist[iter] <- sum(log(row_sums + 1e-300))
    
    # chequeo convergencia
    if (iter > 1 && abs(ll_hist[iter] - ll_hist[iter - 1]) < tol) {
      ll_hist <- ll_hist[1:iter]
      break
    }
    
    # asignar nuevos
    mu <- mu_new; beta <- beta_new; Sigma <- Sigma_new
    # opcional: actualizar grid si theta cambió mucho (no implementado)
  } # end iter
  
  return(list(mu = mu, beta = beta, Sigma = Sigma,
              alpha = alpha, tau = tau, theta = theta,
              loglik = ll_hist, E_w = E_w, E_1overw = E_1overw))
}




# ------------------ EJEMPLO DE SIMULACIÓN Y AJUSTE ------------------



n <- 1000
p <- 2
# parámetros verdaderos


mu0 <- c(0, 0)

beta0 <- c(0.4, -0.2)

Sigma0 <- matrix(c(1, 0.3, 0.3, 1), 2, 2)
Sigma0 

alpha0 <- 2.5; tau0 <- 1.8; theta0 <- 1.2


# sim W e X
W <- rinvburr(n, shape1 = alpha0, shape2 = tau0, scale = theta0)
Z <- matrix(rnorm(n * p), nrow = n, ncol = p) %*% chol(Sigma0)
X <- matrix(0, nrow = n, ncol = p)
for (i in 1:n) X[i, ] <- mu0 + beta0 * W[i] + sqrt(W[i]) * Z[i, ]




# ajuste
fit_mv2 <- fit_mvm_invburr_mv2(X, maxiter = 80, grid_len = 150)
print(fit_mv2[c("mu","beta","Sigma","alpha","tau","theta")])
plot(fit_mv2$loglik, type = "l", xlab = "Iter", ylab = "Log-lik approx",
     main = "Convergencia (MV 2D)")





















# EM-ECME para MNVM con W ~ Inverse-Burr (p = 2), ECME para (alpha,tau,theta)
# Requisitos: install.packages(c("actuar","mvtnorm"))
library(actuar)
library(mvtnorm)




fit_mvm_invburr_mv2_ecme <- function(X, init = NULL, maxiter = 150, tol = 1e-6,
                                     grid_len = 200, w_min_q = 1e-6, w_max_q = 0.999) {
  X <- as.matrix(X)
  n <- nrow(X); p <- ncol(X)
  if (p != 2) stop("Esta función está pensada para p = 2.")
  
  # inicializaciones
  if (is.null(init)) {
    mu <- colMeans(X)
    beta <- rep(0, p)
    Sigma <- cov(X)
    alpha <- 2; tau <- 1; theta <- 1
  } else {
    mu <- init$mu; beta <- init$beta; Sigma <- init$Sigma
    alpha <- init$alpha; tau <- init$tau; theta <- init$theta
  }
  
  makePD <- function(S) {
    ev <- eigen(S, symmetric = TRUE)
    ev$val[ev$val < 1e-8] <- 1e-8
    S_pd <- ev$vec %*% diag(ev$val) %*% t(ev$vec)
    return(S_pd)
  }
  Sigma <- makePD(Sigma)
  
  ll_hist <- numeric(maxiter)
  
  # construir grid en w usando cuantiles de la prior basada en la init
  prior_samp <- rinvburr(20000, shape1 = max(alpha,1e-2), shape2 = max(tau,1e-2), scale = max(theta,1e-2))
  w_lo <- max(1e-8, quantile(prior_samp, probs = w_min_q))
  w_hi <- quantile(prior_samp, probs = w_max_q)
  logw_grid <- seq(log(w_lo), log(w_hi), length.out = grid_len)
  w_grid <- exp(logw_grid)
  dw <- diff(w_grid); dw <- c(dw, tail(dw,1))
  
  # Pre-cálculo de la "matriz normal" que NO depende de (alpha,tau,theta)
  # norm_mat[i,j] = dmvnorm(X[i,], mean = mu + beta*w_j, sigma = w_j * Sigma)
  # COMO mu/beta/Sigma cambian en cada iteración, recalculamos norm_mat dentro del bucle,
  # pero dentro de una iteración lo mantenemos fijo para optim. Sólo optim varía prior.
  for (iter in 1:maxiter) {
    # --- construir norm_mat para la iteración actual (depende de mu,beta,Sigma) ---
    norm_mat <- matrix(0, nrow = n, ncol = grid_len)
    for (j in seq_len(grid_len)) {
      wj <- w_grid[j]
      mean_j <- mu + beta * wj
      cov_j <- Sigma * wj
      # proteger cov singular
      cov_j <- makePD(cov_j)
      norm_mat[, j] <- dmvnorm(X, mean = mean_j, sigma = cov_j, log = FALSE)
    }
    
    # Función objetivo para ECME: -log-likelihood marginal aproximada
    neg_marginal_ll <- function(par) {
      a <- par[1]; b <- par[2]; th <- par[3]
      if (any(par <= 0) || any(!is.finite(par))) return(1e20)
      # prior en la malla
      prior_vals <- dinvburr(w_grid, shape1 = a, shape2 = b, scale = th)
      prior_vals[prior_vals < 1e-300] <- 1e-300
      weight_vec <- prior_vals * dw
      # marg_i = sum_j norm_mat[i,j] * weight_vec[j]
      marg <- as.numeric(norm_mat %*% weight_vec)
      # evitar 0
      if (any(marg <= 0)) {
        # penalizar fuertemente si marg tiene ceros (params incompatibles con datos)
        return(1e12 + sum((marg <= 0)) * 1e6)
      }
      val <- - sum(log(marg))
      return(val)
    }
    
    # --- E-step aproximada con la prior actual para obtener posteriors y expectativas ---
    prior_curr <- dinvburr(w_grid, shape1 = alpha, shape2 = tau, scale = theta)
    prior_curr[prior_curr < 1e-300] <- 1e-300
    dens_post_unnorm <- t(t(norm_mat) * (prior_curr * dw))  # n x grid_len
    row_sums <- rowSums(dens_post_unnorm)
    row_sums[row_sums <= 0] <- 1e-300
    post_w <- dens_post_unnorm / row_sums
    E_w <- as.numeric(post_w %*% w_grid)
    E_1overw <- as.numeric(post_w %*% (1 / w_grid))
    # E_logpdfW no es necesaria aquí porque hacemos ECME (optim de marginal), pero la dejamos si se precisa
    
    # --- M-step para mu, beta, Sigma (cerradas / matrices) ---
    S1 <- sum(E_1overw); Sw <- sum(E_w)
    Sx1 <- colSums(X * E_1overw)
    Sx <- colSums(X)
    Mmat <- matrix(c(S1, n, n, Sw), nrow = 2, byrow = TRUE)
    rhs_mat <- rbind(Sx1, Sx)
    sol <- solve(Mmat, rhs_mat)
    mu_new <- as.numeric(sol[1, ])
    beta_new <- as.numeric(sol[2, ])
    
    # Sigma update
    mu_mat <- matrix(mu_new, nrow = n, ncol = p, byrow = TRUE)
    diffs <- X - mu_mat
    Sigma_sum <- matrix(0, nrow = p, ncol = p)
    for (i in 1:n) {
      ai <- E_1overw[i]; bi <- E_w[i]
      xi_mu <- matrix(diffs[i, ], ncol = 1)
      term <- ai * (xi_mu %*% t(xi_mu)) -
        (xi_mu %*% matrix(beta_new, nrow = 1)) -
        (matrix(beta_new, ncol = 1) %*% t(xi_mu)) +
        bi * (matrix(beta_new, ncol = 1) %*% matrix(beta_new, nrow = 1))
      Sigma_sum <- Sigma_sum + term
    }
    Sigma_new <- Sigma_sum / n
    Sigma_new <- makePD(Sigma_new)
    
    # --- ECME: optimizar la verosimilitud marginal aprox directamente para (alpha,tau,theta) ---
    init_par <- c(alpha, tau, theta)
    opt <- tryCatch(
      optim(init_par, neg_marginal_ll, method = "L-BFGS-B",
            lower = c(1e-6, 1e-6, 1e-6), control = list(maxit = 300)),
      error = function(e) NULL
    )
    if (!is.null(opt) && opt$convergence == 0 && all(is.finite(opt$par))) {
      alpha <- opt$par[1]; tau <- opt$par[2]; theta <- opt$par[3]
      # actualizar prior_curr por si se usa después (opcional)
      prior_curr <- dinvburr(w_grid, shape1 = alpha, shape2 = tau, scale = theta)
      prior_curr[prior_curr < 1e-300] <- 1e-300
    } else {
      warning("optim ECME para params W no convergió en iter ", iter)
      # si falla, dejamos alpha,tau,theta anteriores
    }
    
    # --- calcular log-lik marginal aproximada con los parámetros actualizados ---
    weight_vec_curr <- prior_curr * dw
    marg_now <- as.numeric(norm_mat %*% weight_vec_curr)
    ll_hist[iter] <- sum(log(marg_now + 1e-300))
    
    # chequeo convergencia
    if (iter > 1 && abs(ll_hist[iter] - ll_hist[iter - 1]) < tol) {
      ll_hist <- ll_hist[1:iter]; break
    }
    
    # asignar nuevos parámetros para la siguiente iteración
    mu <- mu_new; beta <- beta_new; Sigma <- Sigma_new
    # opcional: si theta cambió mucho, podríamos reconstruir la grilla (no implementado automáticamente)
  } # end iter
  
  return(list(mu = mu, beta = beta, Sigma = Sigma,
              alpha = alpha, tau = tau, theta = theta,
              loglik = ll_hist, E_w = E_w, E_1overw = E_1overw))
}

# ------------------ EJEMPLO RÁPIDO ------------------

n <- 1000

p <- 2

mu0 <- c(0, 0)
beta0 <- c(0.4, -0.2)
Sigma0 <- matrix(c(1,0.3,0.3,1),2,2)



alpha0 <- 2.5; tau0 <- 1.8; theta0 <- 1.2


W <- rinvburr(n, shape1 = alpha0, shape2 = tau0, scale = theta0)
Z <- matrix(rnorm(n * p), nrow = n, ncol = p) %*% chol(Sigma0)
Xsim <- matrix(0, nrow = n, ncol = p)


for (i in 1:n) Xsim[i, ] <- mu0 + beta0 * W[i] + sqrt(W[i]) * Z[i, ]



fit_ecme <- fit_mvm_invburr_mv2_ecme(Xsim, maxiter = 60, grid_len = 150)
print(fit_ecme[c("mu","beta","Sigma","alpha","tau","theta")])
plot(fit_ecme$loglik, type = "l", main = "Convergencia EM-ECME (2D)")
















































