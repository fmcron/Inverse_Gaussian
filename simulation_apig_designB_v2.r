# ============================================================
# APIG — Monte Carlo simulation study (version 2, corrected, Design B)
#
# Changes with respect to the first version:
#  (1) eta is allowed to be any real number. The score equation
#      g(eta) = 1/eta - 1/(exp(eta) - 1) = mean(Fbar_IG) has a unique
#      root for every mean(Fbar_IG) in (0,1); it is negative when the
#      mean exceeds 1/2. The first version restricted eta > 0 and, when
#      no sign change was found, returned 1/mean(Fbar_IG), which is not
#      a root.
#  (2) SE(eta_hat) now includes the term 1/I_eta_eta. The first version
#      propagated only the variance of (mu_hat, lambda_hat) with the sample
#      held fixed. The corrected variance equals the (eta, eta) element of
#      the inverse of the full 3 x 3 observed information:
#        Var(eta_hat) = d' Sigma_profile d + 1 / (n * i_eta(eta_hat)),
#      with d = d eta_hat(mu, lambda) / d(mu, lambda) at fixed data and
#      i_eta(eta) = 1/eta^2 - 1/(4 sinh(eta/2)^2).
#  (3) LSE and MPS estimate (mu, lambda, eta) jointly with their own
#      criteria (three free parameters). The first version obtained eta from
#      the likelihood score equation and optimised only (mu, lambda).
#  (4) Parallel RNG is reproducible (L'Ecuyer streams); replications in
#      which the random-number generator fails are discarded and counted in
#      Fail_rate instead of being silently shortened.
#  (5) The routing column is now Pct_alpha_gt50 (proportion of replications
#      with alpha_hat > 50); the name APIG-L is no longer used.
#
# Output files carry the prefix out_prefix so that they do not overwrite
# the results of the first version.
# ============================================================

library(tidyverse)
library(parallel)

RNGkind("L'Ecuyer-CMRG")
set.seed(2025)
out_prefix <- "B2_"

# ============================================================
# SECTION 1: Inverse Gaussian building blocks
# ============================================================

pig <- function(x, mu, lambda) {
  t1 <- pnorm(sqrt(lambda / x) * (x / mu - 1))
  t2 <- exp(2 * lambda / mu) * pnorm(-sqrt(lambda / x) * (x / mu + 1))
  pmin(pmax(t1 + t2, 1e-12), 1 - 1e-12)
}

dig <- function(x, mu, lambda) {
  pmax(sqrt(lambda / (2 * pi * x^3)) *
       exp(-lambda * (x - mu)^2 / (2 * mu^2 * x)), 1e-300)
}

# ============================================================
# SECTION 2: APIG distribution (eta = log(alpha), any real eta)
#
# f(x)  = eta / (1 - exp(-eta)) * exp(-eta * Fbar_IG(x)) * f_IG(x)
# F(x)  = (exp(eta * F_IG(x)) - 1) / (exp(eta) - 1)
# ============================================================

# log( eta / (1 - exp(-eta)) ), valid for eta > 0 and eta < 0; value 0 at eta = 0
log_cnorm <- function(eta) {
  if (abs(eta) < 1e-8) return(0)
  log(abs(eta)) - log(abs(expm1(-eta)))
}

papig <- function(x, mu, lambda, eta) {
  F0 <- pig(x, mu, lambda)
  if (abs(eta) < 1e-8) return(F0)
  if (eta > 0) (exp(-eta * (1 - F0)) - exp(-eta)) / (-expm1(-eta))
  else         expm1(eta * F0) / expm1(eta)
}

loglik_apig <- function(mu, lambda, eta, x) {
  if (mu <= 0 || lambda <= 0) return(-1e10)
  n    <- length(x)
  Fbar <- 1 - pig(x, mu, lambda)
  fx   <- dig(x, mu, lambda)
  ll   <- n * log_cnorm(eta) - eta * sum(Fbar) + sum(log(fx))
  if (!is.finite(ll)) return(-1e10)
  ll
}

# ============================================================
# SECTION 3: Solver for eta (score equation), unique root in R
#
#   g(eta) = 1/eta - 1/(exp(eta) - 1) = mean(Fbar_IG(x_i; mu, lambda))
#
# g is strictly decreasing, g(0) = 1/2 and g(-t) = 1 - g(t).
# Hence: root > 0 if the mean is < 1/2, root < 0 if it is > 1/2.
# ============================================================

g_eta <- function(eta) {
  if (abs(eta) < 1e-4) return(0.5 - eta / 12 + eta^3 / 720)
  1 / eta - 1 / expm1(eta)
}

solve_eta <- function(mu, lambda, x) {
  cbar <- mean(1 - pig(x, mu, lambda))
  if (!is.finite(cbar) || cbar <= 0 || cbar >= 1) return(NA_real_)
  if (abs(cbar - 0.5) < 1e-12) return(0)
  flip <- cbar > 0.5
  c0   <- if (flip) 1 - cbar else cbar          # c0 in (0, 1/2)
  hi   <- max(2 / c0, 100)                       # g(hi) - c0 < 0
  root <- tryCatch(
    uniroot(function(e) g_eta(e) - c0, c(1e-10, hi),
            tol = 1e-12, maxiter = 1000)$root,
    error = function(e) NA_real_)
  if (flip) -root else root
}

# Per-observation Fisher information for eta: -E[d2 l / d eta2]
info_eta1 <- function(eta) {
  if (abs(eta) < 0.05) return(1 / 12 - eta^2 / 240 + eta^4 / 6048)
  1 / eta^2 - 1 / (4 * sinh(eta / 2)^2)
}

# Central-difference Hessian with relative steps
num_hess <- function(fn, par, rel = 1e-4) {
  p <- length(par)
  h <- rel * pmax(abs(par), 1e-3)
  H <- matrix(0, p, p)
  for (i in 1:p) for (j in i:p) {
    ei <- numeric(p); ej <- numeric(p)
    ei[i] <- h[i];    ej[j] <- h[j]
    vals <- c(fn(par + ei + ej), fn(par + ei - ej),
              fn(par - ei + ej), fn(par - ei - ej))
    if (any(!is.finite(vals)) || any(vals >= 1e9)) return(matrix(NA_real_, p, p))
    H[i, j] <- H[j, i] <- (vals[1] - vals[2] - vals[3] + vals[4]) /
                          (4 * h[i] * h[j])
  }
  H
}

fail_list <- function() {
  list(mu = NA_real_, lambda = NA_real_, eta = NA_real_, alpha = NA_real_,
       se_mu = NA_real_, se_lambda = NA_real_, se_eta = NA_real_,
       se_alpha = NA_real_, gt50 = NA, converged = FALSE)
}

# ============================================================
# SECTION 4: MLE — two steps
#   Step 1: optimise the profile log-likelihood over (mu, lambda); eta is
#           the root of the score equation at each evaluation.
#   Step 2: eta_hat = root at (mu_hat, lambda_hat).
#   SE(mu), SE(lambda): inverse of the profile Hessian (central differences).
#   SE(eta): Var = d' Sigma d + 1/(n i_eta(eta_hat))  (see header).
# ============================================================

fit_unified <- function(x) {
  n   <- length(x)
  mu0 <- mean(x)
  la0 <- mu0^3 / var(x)
  if (!is.finite(la0) || la0 <= 0) la0 <- mu0

  obj_profile <- function(par) {
    mu <- par[1]; lambda <- par[2]
    if (mu <= 0 || lambda <= 0) return(1e10)
    eta <- tryCatch(solve_eta(mu, lambda, x), error = function(e) NA_real_)
    if (is.na(eta)) return(1e10)
    ll <- loglik_apig(mu, lambda, eta, x)
    if (!is.finite(ll)) return(1e10)
    -ll
  }

  opt <- tryCatch(
    optim(par = c(mu0, la0), fn = obj_profile, method = "L-BFGS-B",
          lower = c(1e-6, 1e-6),
          control = list(maxit = 10000, factr = 1e7, pgtol = 1e-10)),
    error = function(e) NULL)

  if (is.null(opt) || opt$convergence > 1) return(fail_list())

  mu_hat     <- opt$par[1]
  lambda_hat <- opt$par[2]
  eta_hat    <- tryCatch(solve_eta(mu_hat, lambda_hat, x),
                         error = function(e) NA_real_)
  if (is.na(eta_hat)) {
    out <- fail_list(); out$mu <- mu_hat; out$lambda <- lambda_hat
    return(out)
  }
  alpha_hat <- exp(eta_hat)

  # Profile Hessian -> covariance of (mu_hat, lambda_hat)
  H     <- num_hess(obj_profile, c(mu_hat, lambda_hat))
  Sigma <- tryCatch(solve(H), error = function(e) matrix(NA_real_, 2, 2))
  pos   <- function(v) if (is.finite(v) && v > 0) sqrt(v) else NA_real_
  se_mu <- pos(Sigma[1, 1])
  se_la <- pos(Sigma[2, 2])

  # Gradient of eta_hat(mu, lambda) at fixed data (central differences)
  step  <- 1e-5 * c(mu_hat, lambda_hat)
  d_eta <- numeric(2)
  for (i in 1:2) {
    pp <- c(mu_hat, lambda_hat); pm <- pp
    pp[i] <- pp[i] + step[i];    pm[i] <- pm[i] - step[i]
    ep <- tryCatch(solve_eta(pp[1], pp[2], x), error = function(e) NA_real_)
    em <- tryCatch(solve_eta(pm[1], pm[2], x), error = function(e) NA_real_)
    d_eta[i] <- (ep - em) / (2 * step[i])
  }
  var_eta <- as.numeric(t(d_eta) %*% Sigma %*% d_eta) +
             1 / (n * info_eta1(eta_hat))
  se_eta   <- pos(var_eta)
  se_alpha <- alpha_hat * se_eta

  list(mu = mu_hat, lambda = lambda_hat, eta = eta_hat, alpha = alpha_hat,
       se_mu = se_mu, se_lambda = se_la, se_eta = se_eta, se_alpha = se_alpha,
       gt50 = (alpha_hat > 50), converged = (opt$convergence == 0))
}

# ============================================================
# SECTION 5: LSE and MPS with three free parameters (mu, lambda, eta)
#   LSE: minimise sum (F(x_(i)) - i/(n+1))^2
#   MPS: maximise sum log( F(x_(i)) - F(x_(i-1)) ),  F(x_(0)) = 0, F(x_(n+1)) = 1
#   Parameters are optimised as (log mu, log lambda, eta), eta in [-50, 100].
#   Two starting points: (moment estimates of mu and lambda, eta from the
#   score equation at those values) and (same mu, lambda, eta = 1); the
#   solution with the smaller criterion is kept.
# ============================================================

fit_free <- function(x, crit = c("lse", "mps")) {
  crit  <- match.arg(crit)
  n     <- length(x)
  xs    <- sort(x)
  probs <- (1:n) / (n + 1)

  obj <- function(par) {
    F <- tryCatch(papig(xs, exp(par[1]), exp(par[2]), par[3]),
                  error = function(e) rep(NA_real_, n))
    if (anyNA(F) || any(!is.finite(F))) return(1e10)
    v <- if (crit == "lse") {
      sum((F - probs)^2)
    } else {
      -sum(log(pmax(diff(c(0, F, 1)), 1e-300)))
    }
    if (!is.finite(v)) 1e10 else v
  }

  mu0 <- mean(x)
  la0 <- mu0^3 / var(x)
  if (!is.finite(la0) || la0 <= 0) la0 <- mu0
  e0  <- tryCatch(solve_eta(mu0, la0, x), error = function(e) NA_real_)
  e0  <- if (is.finite(e0)) min(max(e0, -20), 50) else 1

  lower <- c(log(1e-6), log(1e-6), -50)
  upper <- c(log(1e6),  log(1e6),  100)
  starts <- list(c(log(mu0), log(la0), e0), c(log(mu0), log(la0), 1))

  best <- NULL
  for (s in starts) {
    o <- tryCatch(
      optim(s, obj, method = "L-BFGS-B", lower = lower, upper = upper,
            control = list(maxit = 2000, factr = 1e7)),
      error = function(e) NULL)
    if (!is.null(o) && (is.null(best) || o$value < best$value)) best <- o
  }
  if (is.null(best)) return(fail_list())

  eta_hat <- best$par[3]
  list(mu = exp(best$par[1]), lambda = exp(best$par[2]),
       eta = eta_hat, alpha = exp(eta_hat),
       gt50 = (exp(eta_hat) > 50), converged = (best$convergence == 0))
}

fit_lse <- function(x) fit_free(x, "lse")
fit_mps <- function(x) fit_free(x, "mps")

# ============================================================
# SECTION 7: Random number generation by inversion
#   X = F_IG^{-1}( log(1 + U (alpha - 1)) / log(alpha) ),  U ~ U(0,1)
# ============================================================

rapig <- function(n, mu, lambda, alpha) {
  u     <- runif(n)
  pig_u <- log1p(u * (alpha - 1)) / log(alpha)
  pig_u <- pmin(pmax(pig_u, 1e-10), 1 - 1e-10)
  sapply(pig_u, function(p) {
    f  <- function(x) pig(x, mu, lambda) - p
    lo <- 1e-8; hi <- mu * 50
    for (k in 1:50) {
      val <- tryCatch(f(hi), error = function(e) NA)
      if (!is.na(val) && val > 0) break
      hi <- hi * 2
    }
    tryCatch(uniroot(f, c(lo, hi), tol = 1e-10, maxiter = 1000)$root,
             error = function(e) NA_real_)
  })
}

# ============================================================
# SECTION 8: Parâmetros da simulação — FULL RUN
#
# C1-C5: configurações originais (alpha moderado, paper Tabela 1)
# C6-C9: alpha elevado c(5, 100, 1000, 5000)
#         — cobre o intervalo empírico observado nos dados JSE
#         — mu e lambda fixos em (1.5, 1.0) para isolar efeito de alpha
#         — todos estimados pelo estimador unificado APIG
# ============================================================

# DESIGN B (revisao): grade fatorial em phi = lambda/mu e alpha.
# A APIG e uma familia de escala: (mu,lambda) -> (c*mu, c*lambda) deixa eta
# inalterado; so phi = lambda/mu e eta determinam a dificuldade da estimacao.
# Faixa empirica (20 ativos JSE): phi in [0.10, 0.33], eta in [3.95, 10.63].
phi_grid   <- c(0.1, 0.3, 0.7, 1.5)
alpha_grid <- c(5, 100, 1000, 5000, 40000)
mu0        <- 1.5

param_configs <- list()
for (ph in phi_grid) for (al in alpha_grid)
  param_configs[[length(param_configs) + 1]] <-
    list(mu=mu0, lambda=ph * mu0, alpha=al,
         label=sprintf("B: phi=%.1f, alp=%g", ph, al))

# Controlo de invariancia de escala: mu = 100, phi = 0.3
for (al in c(100, 5000))
  param_configs[[length(param_configs) + 1]] <-
    list(mu=100, lambda=0.3 * 100, alpha=al,
         label=sprintf("B-ctrl: mu=100, phi=0.3, alp=%g", al))

sample_sizes <- c(250, 500, 1000)
R            <- 1000
ci_level     <- 0.95
z_alpha_ci   <- qnorm((1 + ci_level) / 2)

cat(sprintf(
  "FULL RUN Abordagem 3 (estimador unificado): %d configs x %d n x %d reps = %d tarefas\n",
  length(param_configs), length(sample_sizes), R,
  length(param_configs) * length(sample_sizes) * R
))

# ============================================================
# SECTION 9: Single replication
# ============================================================

one_rep <- function(n, mu, lambda, alpha) {
  x <- tryCatch(rapig(n, mu, lambda, alpha), error = function(e) NULL)
  # replication discarded if the generator failed (counted in Fail_rate)
  if (is.null(x) || anyNA(x)) return(NULL)

  eta_true <- log(alpha)

  # --- MLE ---
  t0  <- proc.time()["elapsed"]
  mle <- tryCatch(fit_unified(x), error = function(e) fail_list())
  t1  <- proc.time()["elapsed"]

  # Wald coverage for mu, lambda, eta (normal, 95%)
  cover_mu <- cover_la <- cover_eta <- NA
  if (isTRUE(mle$converged) &&
      all(is.finite(c(mle$se_mu, mle$se_lambda, mle$se_eta)))) {
    cover_mu  <- as.integer(abs(mle$mu     - mu)       <= z_alpha_ci * mle$se_mu)
    cover_la  <- as.integer(abs(mle$lambda - lambda)   <= z_alpha_ci * mle$se_lambda)
    cover_eta <- as.integer(abs(mle$eta    - eta_true) <= z_alpha_ci * mle$se_eta)
  }

  # --- LSE (three free parameters) ---
  t0_lse <- proc.time()["elapsed"]
  lse <- tryCatch(fit_lse(x), error = function(e) fail_list())
  t1_lse <- proc.time()["elapsed"]

  # --- MPS (three free parameters) ---
  t0_mps <- proc.time()["elapsed"]
  mps <- tryCatch(fit_mps(x), error = function(e) fail_list())
  t1_mps <- proc.time()["elapsed"]

  list(
    mle = c(mle, list(time = t1 - t0, cover_mu = cover_mu,
                      cover_la = cover_la, cover_eta = cover_eta)),
    lse = c(lse, list(time = t1_lse - t0_lse)),
    mps = c(mps, list(time = t1_mps - t0_mps))
  )
}

# ============================================================
# SECTION 10: Loop principal com mclapply
# ============================================================

grade_cenarios <- expand.grid(cfg_idx = seq_along(param_configs),
                               n       = sample_sizes)
grade_total    <- grade_cenarios[rep(1:nrow(grade_cenarios), each=R), ]
grade_total$rep_idx <- rep(1:R, times=nrow(grade_cenarios))
rownames(grade_total) <- NULL

total_tarefas <- nrow(grade_total)
num_cores     <- max(1, detectCores() - 2)

cat(sprintf("Cores disponíveis: %d\n", num_cores))

t_start <- proc.time()["elapsed"]

reps_todas <- mclapply(1:total_tarefas, function(i) {
  idx  <- grade_total$cfg_idx[i]
  n    <- grade_total$n[i]
  cfg  <- param_configs[[idx]]
  res  <- tryCatch(one_rep(n, cfg$mu, cfg$lambda, cfg$alpha),
                   error = function(e) NULL)
  if (!is.null(res))
    res$meta <- list(Config=cfg$label, n=n,
                     mu_true=cfg$mu, lambda_true=cfg$lambda,
                     alpha_true=cfg$alpha, eta_true=log(cfg$alpha))
  res
}, mc.cores=num_cores, mc.set.seed=TRUE)

cat(sprintf("Concluído em %.2f segundos.\n", proc.time()["elapsed"] - t_start))

# Checkpoint: guarda as replicas brutas antes da agregacao
saveRDS(reps_todas, paste0(out_prefix, "sim_reps_raw.rds"))
cat("Replicas brutas salvas.\n")

# ============================================================
# SECTION 11: Agregação dos resultados
# ============================================================

all_results <- list()

for (cfg in param_configs) {
  lbl       <- cfg$label
  eta_true  <- log(cfg$alpha)

  for (n in sample_sizes) {
    reps_ok <- Filter(function(r) {
      !is.null(r) && !is.null(r$meta) &&
        r$meta$Config == lbl && r$meta$n == n
    }, reps_todas)

    n_ok      <- length(reps_ok)
    fail_rate <- 1 - n_ok / R

    for (est in c("mle", "lse", "mps")) {
      vals <- lapply(reps_ok, function(r) r[[est]])

      mu_hat  <- sapply(vals, function(v) v$mu)
      la_hat  <- sapply(vals, function(v) v$lambda)
      eta_hat <- sapply(vals, function(v) v$eta)
      al_hat  <- sapply(vals, function(v) v$alpha)
      conv    <- sapply(vals, function(v) isTRUE(v$converged))
      times   <- sapply(vals, function(v) v$time)
      gt50    <- sapply(vals, function(v) isTRUE(v$gt50))

      ok_idx    <- which(conv & is.finite(mu_hat) & is.finite(la_hat) &
                           is.finite(eta_hat))
      conv_rate <- length(ok_idx) / max(n_ok, 1)

      # Proporção de routing por regime
      regime_gt50 <- mean(gt50[ok_idx])

      row <- data.frame(
        Config      = lbl,
        mu_true     = cfg$mu,
        lambda_true = cfg$lambda,
        alpha_true  = cfg$alpha,
        eta_true    = eta_true,
        n           = n,
        Estimator   = toupper(est),
        R_total     = R,
        R_ok        = n_ok,
        Fail_rate   = round(fail_rate, 4),
        Conv_rate   = round(conv_rate, 4),
        # Bias — mu e lambda
        Bias_mu     = round(mean(mu_hat[ok_idx],  na.rm=TRUE) - cfg$mu,      6),
        Bias_lambda = round(mean(la_hat[ok_idx],  na.rm=TRUE) - cfg$lambda,  6),
        # Bias — eta (parâmetro identificável) e alpha
        Bias_eta    = round(mean(eta_hat[ok_idx], na.rm=TRUE) - eta_true,    6),
        Bias_alpha  = round(mean(al_hat[ok_idx],  na.rm=TRUE) - cfg$alpha,   6),
        # Bias relativo de alpha: (alpha_hat - alpha_true) / alpha_true
        Bias_alpha_rel = round(
          mean((al_hat[ok_idx] - cfg$alpha) / cfg$alpha, na.rm=TRUE), 6),
        # RMSE — mu e lambda
        RMSE_mu     = round(sqrt(mean((mu_hat[ok_idx] - cfg$mu)^2,     na.rm=TRUE)), 6),
        RMSE_lambda = round(sqrt(mean((la_hat[ok_idx] - cfg$lambda)^2, na.rm=TRUE)), 6),
        # RMSE — eta (critério principal, comparável entre C1-C9)
        RMSE_eta    = round(sqrt(mean((eta_hat[ok_idx] - eta_true)^2,  na.rm=TRUE)), 6),
        # RMSE absoluto de alpha (comparável apenas dentro de C1-C5)
        RMSE_alpha  = round(sqrt(mean((al_hat[ok_idx] - cfg$alpha)^2,  na.rm=TRUE)), 6),
        # RMSE relativo de alpha: sqrt(mean(((alpha_hat-alpha_true)/alpha_true)^2))
        # Comparável entre TODAS as configurações C1-C9
        RMSE_alpha_rel = round(
          sqrt(mean(((al_hat[ok_idx] - cfg$alpha) / cfg$alpha)^2, na.rm=TRUE)), 6),
        # Custo computacional
        Mean_time_s = round(mean(times, na.rm=TRUE), 5),
        # Routing
        Pct_alpha_gt50 = round(regime_gt50, 4),
        stringsAsFactors = FALSE
      )

      # CI coverage e precisão dos SE — apenas MLE
      if (est == "mle") {
        row$Cover_mu  <- round(mean(sapply(vals[ok_idx], function(v) v$cover_mu),  na.rm=TRUE), 4)
        row$Cover_la  <- round(mean(sapply(vals[ok_idx], function(v) v$cover_la),  na.rm=TRUE), 4)
        row$Cover_eta <- round(mean(sapply(vals[ok_idx], function(v) v$cover_eta), na.rm=TRUE), 4)

        # Precisão dos SE (standard error accuracy) — Revisor 1 & 2
        # Rácio entre SE analítico médio e desvio padrão empírico das estimativas
        # Rácio próximo de 1 indica SE bem calibrados
        # SE analítico médio
        mean_se_mu  <- mean(sapply(vals[ok_idx], function(v) v$se_mu),     na.rm=TRUE)
        mean_se_la  <- mean(sapply(vals[ok_idx], function(v) v$se_lambda), na.rm=TRUE)
        mean_se_eta <- mean(sapply(vals[ok_idx], function(v) v$se_eta),    na.rm=TRUE)

        # Desvio padrão empírico das estimativas ao longo das R replicações
        sd_mu_hat  <- sd(mu_hat[ok_idx],  na.rm=TRUE)
        sd_la_hat  <- sd(la_hat[ok_idx],  na.rm=TRUE)
        sd_eta_hat <- sd(eta_hat[ok_idx], na.rm=TRUE)

        # Rácio SE_analítico / SD_empírico
        row$Mean_SE_mu      <- round(mean_se_mu,  6)
        row$Mean_SE_lambda  <- round(mean_se_la,  6)
        row$Mean_SE_eta     <- round(mean_se_eta, 6)
        row$SD_emp_mu       <- round(sd_mu_hat,   6)
        row$SD_emp_lambda   <- round(sd_la_hat,   6)
        row$SD_emp_eta      <- round(sd_eta_hat,  6)
        row$SE_accuracy_mu  <- round(mean_se_mu  / sd_mu_hat,  4)
        row$SE_accuracy_la  <- round(mean_se_la  / sd_la_hat,  4)
        row$SE_accuracy_eta <- round(mean_se_eta / sd_eta_hat, 4)

        # Proporção de réplicas convergidas em que SE(eta) não é válido (variância <= 0)
        row$Pct_SE_invalid <- round(mean(!is.finite(sapply(vals[ok_idx], function(v) v$se_eta))), 4)

        # Taxa de falha de convergência (complemento da conv_rate dentro dos R_ok)
        # Fail_rate já cobre falhas de geração; esta cobre falhas do optimizador
        n_conv_fail <- sum(!conv, na.rm=TRUE)
        row$Conv_fail_rate <- round(n_conv_fail / max(n_ok, 1), 4)

      } else {
        row$Pct_SE_invalid <- NA
        row$Cover_mu <- row$Cover_la <- row$Cover_eta <- NA
        row$Mean_SE_mu <- row$Mean_SE_lambda <- row$Mean_SE_eta <- NA
        row$SD_emp_mu  <- row$SD_emp_lambda  <- row$SD_emp_eta  <- NA
        row$SE_accuracy_mu <- row$SE_accuracy_la <- row$SE_accuracy_eta <- NA
        row$Conv_fail_rate <- round(sum(!conv, na.rm=TRUE) / max(n_ok, 1), 4)
      }

      key <- paste0(lbl, "_n", n, "_", est)
      all_results[[key]] <- row
    }
  }
}

sim_results <- do.call(rbind, all_results)
rownames(sim_results) <- NULL

# ============================================================
# SECTION 12: Output — consola, CSVs e gráficos
# ============================================================

cat("\n============================================================\n")
cat("BIAS E RMSE — ESTIMADOR APIG\n")
cat("============================================================\n")

print(sim_results[, c("Config", "n", "Estimator",
                       "Bias_mu", "Bias_lambda", "Bias_eta",
                       "RMSE_mu", "RMSE_lambda", "RMSE_eta",
                       "Pct_alpha_gt50")],
      row.names=FALSE, digits=4)

cat("\n============================================================\n")
cat("RMSE E BIAS DE ALPHA — ABSOLUTO, RELATIVO E EM ESCALA log\n")
cat("  RMSE_eta:       critério principal — comparável entre C1-C9\n")
cat("  RMSE_alpha_rel: RMSE relativo — comparável entre C1-C9\n")
cat("  RMSE_alpha:     RMSE absoluto — comparável apenas dentro de C1-C5\n")
cat("============================================================\n")

print(sim_results[, c("Config", "alpha_true", "eta_true", "n", "Estimator",
                       "RMSE_eta", "Bias_alpha_rel", "RMSE_alpha_rel", "RMSE_alpha")],
      row.names=FALSE, digits=4)

cat("\n============================================================\n")
cat("CONVERGÊNCIA, FALHAS E CUSTO COMPUTACIONAL\n")
cat("============================================================\n")

print(sim_results[, c("Config", "n", "Estimator",
                       "Conv_rate", "Conv_fail_rate", "Fail_rate",
                       "Mean_time_s")],
      row.names=FALSE, digits=4)

cat("\n============================================================\n")
cat("PRECISÃO DOS SE (MLE) — rácio SE_analítico / SD_empírico\n")
cat("  Valor próximo de 1.0 indica SE bem calibrados\n")
cat("============================================================\n")

mle_only <- sim_results[sim_results$Estimator == "MLE", ]
print(mle_only[, c("Config", "alpha_true", "n",
                    "Mean_SE_mu",  "SD_emp_mu",  "SE_accuracy_mu",
                    "Mean_SE_lambda", "SD_emp_lambda", "SE_accuracy_la",
                    "Mean_SE_eta", "SD_emp_eta", "SE_accuracy_eta")],
      row.names=FALSE, digits=4)

cat("\n============================================================\n")
cat("CI COVERAGE (MLE) — alvo: 95%\n")
cat("============================================================\n")

print(mle_only[, c("Config", "alpha_true", "n",
                    "Cover_mu", "Cover_la", "Cover_eta")],
      row.names=FALSE, digits=4)

cat("\n============================================================\n")
cat("ROUTING AUTOMÁTICO — proporção com alpha_hat > 50 por config\n")
cat("============================================================\n")

routing_summary <- sim_results %>%
  filter(Estimator == "MLE") %>%
  select(Config, alpha_true, n, Pct_alpha_gt50) %>%
  mutate(Regime = ifelse(Pct_alpha_gt50 > 0.5, "alpha>50 dominante", "alpha<=50 dominante"))

print(routing_summary, row.names=FALSE)

# ============================================================
# SECTION 13: Exportar CSVs
# ============================================================

# CSV 1 — resultados completos
write.csv(sim_results, paste0(out_prefix, "sim_unified_results.csv"), row.names=FALSE)
cat("\nExportado: sim_unified_results.csv\n")

# CSV 2 — Bias e RMSE (eta, mu, lambda)
bias_rmse <- sim_results %>%
  select(Config, alpha_true, eta_true, n, Estimator,
         Bias_mu, Bias_lambda, Bias_eta,
         RMSE_mu, RMSE_lambda, RMSE_eta, Pct_alpha_gt50)
write.csv(bias_rmse, paste0(out_prefix, "sim_bias_rmse.csv"), row.names=FALSE)
cat("Exportado: sim_bias_rmse.csv\n")

# CSV 3 — RMSE de alpha (absoluto, relativo, eta)
rmse_alpha <- sim_results %>%
  select(Config, alpha_true, eta_true, n, Estimator,
         RMSE_eta, Bias_alpha_rel, RMSE_alpha_rel, RMSE_alpha)
write.csv(rmse_alpha, paste0(out_prefix, "sim_rmse_alpha.csv"), row.names=FALSE)
cat("Exportado: sim_rmse_alpha.csv\n")

# CSV 4 — convergência, falhas e custo
conv_cost <- sim_results %>%
  select(Config, alpha_true, n, Estimator,
         Conv_rate, Conv_fail_rate, Fail_rate, Mean_time_s)
write.csv(conv_cost, paste0(out_prefix, "sim_convergence.csv"), row.names=FALSE)
cat("Exportado: sim_convergence.csv\n")

# CSV 5 — CI coverage (MLE)
ci_cov <- mle_only %>%
  select(Config, alpha_true, n, Cover_mu, Cover_la, Cover_eta)
write.csv(ci_cov, paste0(out_prefix, "sim_ci_coverage.csv"), row.names=FALSE)
cat("Exportado: sim_ci_coverage.csv\n")

# CSV 6 (novo) — precisão dos SE (MLE)
se_accuracy <- mle_only %>%
  select(Config, alpha_true, eta_true, n,
         Mean_SE_mu,  SD_emp_mu,  SE_accuracy_mu,
         Mean_SE_lambda, SD_emp_lambda, SE_accuracy_la,
         Mean_SE_eta, SD_emp_eta, SE_accuracy_eta)
write.csv(se_accuracy, paste0(out_prefix, "sim_se_accuracy.csv"), row.names=FALSE)
cat("Exportado: sim_se_accuracy.csv\n")

# CSV 6 — routing automático
write.csv(routing_summary, paste0(out_prefix, "sim_routing.csv"), row.names=FALSE)
cat("Exportado: sim_routing.csv\n")

# ============================================================
# SECTION 14: Gráficos ggplot2
# ============================================================

colors_est <- c("MLE" = "#185FA5", "LSE" = "#D85A30", "MPS" = "#3B6D11")

# --- Plot 1: RMSE(eta) por n e estimador, facetado por Config ---
p1 <- sim_results %>%
  mutate(n = as.numeric(n)) %>%
  ggplot(aes(x=n, y=RMSE_eta, color=Estimator, group=Estimator)) +
  geom_line(linewidth=0.7) +
  geom_point(size=1.8) +
  facet_wrap(~ Config, ncol=3, scales="free_y") +
  scale_x_log10(breaks=sample_sizes) +
  scale_color_manual(values=colors_est) +
  labs(
    title    = "RMSE(η) — Estimador APIG",
    subtitle = "η = log(α) | critério comparável entre todas as configurações",
    x        = "Tamanho amostral (escala log)",
    y        = "RMSE(η)",
    color    = "Estimador"
  ) +
  theme_minimal(base_size=9) +
  theme(plot.title=element_text(face="bold"),
        strip.text=element_text(face="bold", size=8),
        panel.grid.minor=element_blank(),
        legend.position="bottom")

ggsave(paste0(out_prefix, "sim_rmse_eta.pdf"), p1, width=14, height=10)
cat("Exportado: sim_rmse_eta.pdf\n")

# --- Plot 2: Bias(eta) por n e estimador ---
p2 <- sim_results %>%
  mutate(n = as.numeric(n)) %>%
  ggplot(aes(x=n, y=Bias_eta, color=Estimator, group=Estimator)) +
  geom_line(linewidth=0.7) +
  geom_point(size=1.8) +
  geom_hline(yintercept=0, linetype="dashed", color="gray40", linewidth=0.4) +
  facet_wrap(~ Config, ncol=3, scales="free_y") +
  scale_x_log10(breaks=sample_sizes) +
  scale_color_manual(values=colors_est) +
  labs(
    title    = "Bias(η) — Estimador APIG",
    subtitle = "Linha tracejada: bias zero",
    x        = "Tamanho amostral (escala log)",
    y        = "Bias(η)",
    color    = "Estimador"
  ) +
  theme_minimal(base_size=9) +
  theme(plot.title=element_text(face="bold"),
        strip.text=element_text(face="bold", size=8),
        panel.grid.minor=element_blank(),
        legend.position="bottom")

ggsave(paste0(out_prefix, "sim_bias_eta.pdf"), p2, width=14, height=10)
cat("Exportado: sim_bias_eta.pdf\n")

# --- Plot 3: RMSE(mu) e RMSE(lambda) ---
p3 <- sim_results %>%
  mutate(n = as.numeric(n)) %>%
  select(Config, n, Estimator, RMSE_mu, RMSE_lambda) %>%
  pivot_longer(c(RMSE_mu, RMSE_lambda),
               names_to="Parameter", values_to="RMSE") %>%
  mutate(Parameter = recode(Parameter, RMSE_mu="mu", RMSE_lambda="lambda")) %>%
  ggplot(aes(x=n, y=RMSE, color=Estimator, linetype=Parameter, group=interaction(Estimator,Parameter))) +
  geom_line(linewidth=0.7) +
  geom_point(size=1.6) +
  facet_wrap(~ Config, ncol=3, scales="free_y") +
  scale_x_log10(breaks=sample_sizes) +
  scale_color_manual(values=colors_est) +
  labs(
    title    = "RMSE(μ) e RMSE(λ) — Estimador APIG",
    x        = "Tamanho amostral (escala log)",
    y        = "RMSE",
    color    = "Estimador",
    linetype = "Parâmetro"
  ) +
  theme_minimal(base_size=9) +
  theme(plot.title=element_text(face="bold"),
        strip.text=element_text(face="bold", size=8),
        panel.grid.minor=element_blank(),
        legend.position="bottom")

ggsave(paste0(out_prefix, "sim_rmse_mu_lambda.pdf"), p3, width=14, height=10)
cat("Exportado: sim_rmse_mu_lambda.pdf\n")

# --- Plot 4: RMSE relativo de alpha por n (comparável C1-C9) ---
p4 <- sim_results %>%
  mutate(n = as.numeric(n)) %>%
  ggplot(aes(x=n, y=RMSE_alpha_rel, color=Estimator, group=Estimator)) +
  geom_line(linewidth=0.7) +
  geom_point(size=1.8) +
  facet_wrap(~ Config, ncol=3, scales="free_y") +
  scale_x_log10(breaks=sample_sizes) +
  scale_color_manual(values=colors_est) +
  labs(
    title    = "RMSE relativo de α — comparável entre C1-C9",
    subtitle = "RMSE_rel = sqrt(E[((α̂ - α)/α)²])",
    x        = "Tamanho amostral (escala log)",
    y        = "RMSE relativo de α",
    color    = "Estimador"
  ) +
  theme_minimal(base_size=9) +
  theme(plot.title=element_text(face="bold"),
        strip.text=element_text(face="bold", size=8),
        panel.grid.minor=element_blank(),
        legend.position="bottom")

ggsave(paste0(out_prefix, "sim_rmse_alpha_rel.pdf"), p4, width=14, height=10)
cat("Exportado: sim_rmse_alpha_rel.pdf\n")

# --- Plot 5: Taxa de convergência por n e estimador ---
p5 <- sim_results %>%
  mutate(n = as.numeric(n)) %>%
  ggplot(aes(x=n, y=Conv_rate, color=Estimator, group=Estimator)) +
  geom_line(linewidth=0.7) +
  geom_point(size=1.8) +
  facet_wrap(~ Config, ncol=3) +
  scale_x_log10(breaks=sample_sizes) +
  scale_y_continuous(limits=c(0,1), labels=scales::percent) +
  scale_color_manual(values=colors_est) +
  labs(
    title = "Taxa de convergência por tamanho amostral",
    x     = "Tamanho amostral (escala log)",
    y     = "Taxa de convergência",
    color = "Estimador"
  ) +
  theme_minimal(base_size=9) +
  theme(plot.title=element_text(face="bold"),
        strip.text=element_text(face="bold", size=8),
        panel.grid.minor=element_blank(),
        legend.position="bottom")

ggsave(paste0(out_prefix, "sim_convergence.pdf"), p5, width=14, height=10)
cat("Exportado: sim_convergence.pdf\n")

# --- Plot 6: CI coverage de eta (MLE) ---
p6 <- mle_only %>%
  mutate(n = as.numeric(n)) %>%
  ggplot(aes(x=n, y=Cover_eta, group=1)) +
  geom_line(color="#185FA5", linewidth=0.7) +
  geom_point(color="#185FA5", size=1.8) +
  geom_hline(yintercept=0.95, linetype="dashed", color="gray30", linewidth=0.5) +
  facet_wrap(~ Config, ncol=3) +
  scale_x_log10(breaks=sample_sizes) +
  scale_y_continuous(limits=c(0,1), labels=scales::percent) +
  labs(
    title    = "Probabilidade de cobertura do IC de η (MLE) — alvo: 95%",
    subtitle = "Linha tracejada: nível nominal 95%",
    x        = "Tamanho amostral (escala log)",
    y        = "Cobertura de η"
  ) +
  theme_minimal(base_size=9) +
  theme(plot.title=element_text(face="bold"),
        strip.text=element_text(face="bold", size=8),
        panel.grid.minor=element_blank())

ggsave(paste0(out_prefix, "sim_ci_coverage_eta.pdf"), p6, width=14, height=10)
cat("Exportado: sim_ci_coverage_eta.pdf\n")

# --- Plot 7: Custo computacional (tempo médio por replicação) ---
p7 <- sim_results %>%
  mutate(n = factor(n)) %>%
  ggplot(aes(x=n, y=Mean_time_s, fill=Estimator)) +
  geom_col(position="dodge", alpha=0.85, width=0.7) +
  facet_wrap(~ Config, ncol=3, scales="free_y") +
  scale_fill_manual(values=colors_est) +
  labs(
    title = "Custo computacional médio por replicação (segundos)",
    x     = "Tamanho amostral",
    y     = "Tempo (s)",
    fill  = "Estimador"
  ) +
  theme_minimal(base_size=9) +
  theme(plot.title=element_text(face="bold"),
        strip.text=element_text(face="bold", size=8),
        panel.grid.minor=element_blank(),
        legend.position="bottom")

ggsave(paste0(out_prefix, "sim_time.pdf"), p7, width=14, height=10)
cat("Exportado: sim_time.pdf\n")

# --- Plot 8: Routing automático — proporção APIG por n e config ---
p8 <- routing_summary %>%
  mutate(n = as.numeric(n)) %>%
  ggplot(aes(x=n, y=Pct_alpha_gt50, group=Config, color=Config)) +
  geom_line(linewidth=0.7) +
  geom_point(size=1.8) +
  geom_hline(yintercept=0.5, linetype="dashed", color="gray40", linewidth=0.4) +
  scale_x_log10(breaks=sample_sizes) +
  scale_y_continuous(limits=c(0,1), labels=scales::percent) +
  labs(
    title    = "Routing automático — proporção de replicações com alpha_hat > 50",
    subtitle = "Linha tracejada: 50% | acima = alpha_hat > 50 dominante",
    x        = "Tamanho amostral (escala log)",
    y        = "% replicações com alpha_hat > 50",
    color    = "Configuração"
  ) +
  theme_minimal(base_size=9) +
  theme(plot.title=element_text(face="bold"),
        panel.grid.minor=element_blank(),
        legend.position="right")

ggsave(paste0(out_prefix, "sim_routing.pdf"), p8, width=12, height=6)
cat("Exportado: sim_routing.pdf\n")

# ============================================================
# SECTION 15: Guardar objectos R
# ============================================================

save(sim_results, bias_rmse, rmse_alpha, conv_cost, ci_cov,
     routing_summary, param_configs, sample_sizes, R,
     file=paste0(out_prefix, "apig_simulation_unified.RData"))
cat("Exportado: apig_simulation_unified.RData\n")

cat("\n============================================================\n")
cat("Simulação completa.\n")
cat(sprintf("  %d configs x %d tamanhos x %d reps = %d tarefas\n",
            length(param_configs), length(sample_sizes), R,
            length(param_configs) * length(sample_sizes) * R))
cat("============================================================\n")

# --- Plot 6b (novo): Precisão dos SE — rácio SE_analítico / SD_empírico ---
p6b <- mle_only %>%
  mutate(n = as.numeric(n)) %>%
  select(Config, n, SE_accuracy_mu, SE_accuracy_la, SE_accuracy_eta) %>%
  pivot_longer(c(SE_accuracy_mu, SE_accuracy_la, SE_accuracy_eta),
               names_to="Parameter", values_to="SE_ratio") %>%
  mutate(Parameter = recode(Parameter,
                              SE_accuracy_mu  = "mu",
                              SE_accuracy_la  = "lambda",
                              SE_accuracy_eta = "eta")) %>%
  ggplot(aes(x=n, y=SE_ratio, color=Parameter, group=Parameter)) +
  geom_line(linewidth=0.7) +
  geom_point(size=1.8) +
  geom_hline(yintercept=1, linetype="dashed",
             color="gray30", linewidth=0.5) +
  facet_wrap(~ Config, ncol=3) +
  scale_x_log10(breaks=sample_sizes) +
  scale_color_manual(values=c(mu="#185FA5", lambda="#3B6D11", eta="#D85A30")) +
  labs(
    title    = "Precisão dos SE analíticos (MLE) — rácio SE / SD empírico",
    subtitle = "Linha tracejada: rácio = 1 (SE perfeitamente calibrado)",
    x        = "Tamanho amostral (escala log)",
    y        = "SE analítico / SD empírico",
    color    = "Parâmetro"
  ) +
  theme_minimal(base_size=9) +
  theme(plot.title=element_text(face="bold"),
        strip.text=element_text(face="bold", size=8),
        panel.grid.minor=element_blank(),
        legend.position="bottom")

ggsave(paste0(out_prefix, "sim_se_accuracy.pdf"), p6b, width=14, height=10)
cat("Exportado: sim_se_accuracy.pdf\n")

# --- Plot 5b (novo): Taxa de falha do optimizador ---
p5b <- sim_results %>%
  mutate(n = as.numeric(n)) %>%
  ggplot(aes(x=n, y=Conv_fail_rate, color=Estimator, group=Estimator)) +
  geom_line(linewidth=0.7) +
  geom_point(size=1.8) +
  facet_wrap(~ Config, ncol=3) +
  scale_x_log10(breaks=sample_sizes) +
  scale_y_continuous(labels=scales::percent) +
  scale_color_manual(values=colors_est) +
  labs(
    title = "Taxa de falha de convergência do optimizador",
    x     = "Tamanho amostral (escala log)",
    y     = "Taxa de falha",
    color = "Estimador"
  ) +
  theme_minimal(base_size=9) +
  theme(plot.title=element_text(face="bold"),
        strip.text=element_text(face="bold", size=8),
        panel.grid.minor=element_blank(),
        legend.position="bottom")

ggsave(paste0(out_prefix, "sim_conv_fail.pdf"), p5b, width=14, height=10)
cat("Exportado: sim_conv_fail.pdf\n")

# Actualizar RData com todos os novos objectos
save(sim_results, bias_rmse, rmse_alpha, conv_cost, ci_cov,
     se_accuracy, routing_summary, param_configs, sample_sizes, R,
     file=paste0(out_prefix, "apig_simulation_unified.RData"))
cat("Exportado: apig_simulation_unified.RData (actualizado)\n")
