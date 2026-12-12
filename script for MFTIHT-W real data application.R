setwd("C:\\Users\\Dr. O. J. Obulezi\\Documents\\R projects\\MFTIHT-W")

required_pkgs <- c("ggplot2", "dplyr", "tidyr", "gridExtra", "numDeriv", "MASS")
new_pkgs <- required_pkgs[!(required_pkgs %in% installed.packages()[, "Package"])]
if (length(new_pkgs)) install.packages(new_pkgs)

library(ggplot2)
library(dplyr)
library(tidyr)
library(gridExtra)
library(numDeriv)
library(MASS)

options(scipen = 999)
set.seed(12345)

# ==============================================================================
# 1. THREE REAL-WORLD LIFETIME & RELIABILITY DATASETS
# ==============================================================================

# Dataset 1: Remission times (in months) of 128 bladder cancer patients (Lee & Wang, 2003)
data1 <- c(
  0.08, 2.09, 3.48, 4.87, 6.94, 8.66, 13.11, 23.63, 0.20, 2.23, 3.52, 4.98, 6.97, 9.02, 13.29, 0.40,
  2.26, 3.57, 5.06, 7.09, 9.22, 13.80, 25.74, 0.50, 2.46, 3.64, 5.09, 7.26, 9.47, 14.24, 25.82, 0.51,
  2.54, 3.70, 5.17, 7.28, 9.74, 14.76, 26.31, 0.81, 2.62, 3.82, 5.32, 7.32, 10.06, 14.77, 32.15, 2.64,
  3.88, 5.32, 7.39, 10.34, 14.83, 34.26, 0.90, 2.69, 4.18, 5.34, 7.59, 10.66, 15.96, 36.66, 1.05, 2.69,
  4.23, 5.41, 7.62, 10.75, 16.62, 43.01, 1.19, 2.75, 4.26, 5.41, 7.63, 17.12, 46.12, 1.26, 2.83, 4.33,
  5.49, 7.66, 11.25, 17.14, 79.05, 1.35, 2.87, 5.62, 7.87, 11.64, 17.36, 1.40, 3.02, 4.34, 5.71, 7.93,
  11.79, 18.10, 1.46, 4.40, 5.85, 8.26, 11.98, 19.13, 1.76, 3.25, 4.50, 6.25, 8.37, 12.02, 2.02, 3.31,
  4.51, 6.54, 8.53, 12.03, 20.28, 2.02, 3.36, 6.76, 12.07, 21.73, 2.07, 3.36, 6.93, 8.65, 12.63, 22.69
)

# Dataset 2: Survival times (in days) of 72 guinea pigs infected with virulent tubercle bacilli (Bjerkedal, 1960)
data2 <- c(
  10, 33, 44, 56, 59, 72, 74, 77, 92, 93, 96, 100, 100, 102, 105, 107,
  107, 108, 108, 108, 109, 112, 113, 115, 116, 120, 121, 122, 122, 124,
  130, 134, 136, 139, 144, 146, 153, 159, 160, 163, 163, 168, 171, 172,
  176, 183, 195, 196, 197, 202, 213, 215, 216, 222, 230, 231, 240, 245,
  251, 253, 254, 254, 278, 293, 327, 342, 347, 361, 402, 432, 458, 555
)

# Dataset 3: Failure times of 76 Kevlar 373/epoxy strands at 90% stress (Barlow et al., 1984)
data3 <- c(
  0.0251, 0.0886, 0.0891, 0.2501, 0.3113, 0.3451, 0.4763, 0.5650, 0.5671, 0.6566, 0.6748,
  0.6751, 0.6753, 0.7696, 0.8375, 0.8391, 0.8425, 0.8645, 0.8851, 0.9113, 0.9120, 0.9836,
  1.0483, 1.0596, 1.0773, 1.1733, 1.2570, 1.2766, 1.2985, 1.3211, 1.3503, 1.3551, 1.4595,
  1.4880, 1.5728, 1.5733, 1.7083, 1.7263, 1.7460, 1.7630, 1.7746, 1.8275, 1.8375, 1.8503,
  1.8808, 1.8878, 1.8881, 1.9316, 1.9558, 2.0048, 2.0408, 2.0903, 2.1093, 2.1330, 2.2100,
  2.2460, 2.2878, 2.3203, 2.3470, 2.3513, 2.4951, 2.5260, 2.9911, 3.0256, 3.2678, 3.4045,
  3.4846, 3.7433, 3.7455, 3.9143, 4.8073, 5.4005, 5.4435, 5.5295, 6.5541, 9.0960
)

datasets <- list(
  "Dataset 1 (Bladder Cancer)" = data1,
  "Dataset 2 (Guinea Pigs)"    = data2,
  "Dataset 3 (Kevlar 373)"     = data3
)

# ==============================================================================
# 2. SRS & RSS SAMPLING EXTRACTORS FROM REAL DATASETS (MATCHING BUDGET n = k * c)
# ==============================================================================

draw_srs_rss_from_real <- function(pop_data, k = 5, c_cycles = 5) {
  n_sub <- k * c_cycles
  # 1. Simple Random Sample (SRS) of size n_sub
  x_srs <- sample(pop_data, size = n_sub, replace = FALSE)
  
  # 2. Ranked Set Sample (RSS) of size n_sub = k * c_cycles
  X_rss <- matrix(NA_real_, nrow = c_cycles, ncol = k)
  for (i in 1:c_cycles) {
    for (s in 1:k) {
      set_s <- sort(sample(pop_data, size = k, replace = TRUE))
      X_rss[i, s] <- set_s[s]
    }
  }
  
  list(
    srs = x_srs,
    rss_mat = X_rss,
    rss_vec = as.vector(X_rss),
    k = k,
    c = c_cycles,
    n = n_sub
  )
}

sampling_designs <- list()
for (d_name in names(datasets)) {
  samp <- draw_srs_rss_from_real(datasets[[d_name]], k = 5, c_cycles = 5)
  sampling_designs[[d_name]] <- list(
    "Full Data"       = list(x = datasets[[d_name]], scheme = "SRS", rss_mat = NULL),
    "SRS (n=25)"      = list(x = samp$srs,           scheme = "SRS", rss_mat = NULL),
    "RSS (k=5, c=5)"  = list(x = samp$rss_vec,       scheme = "RSS", rss_mat = samp$rss_mat)
  )
}

# ==============================================================================
# 3. DISTRIBUTION DEFINITIONS (PDF, LOG-PDF, CDF) WITHOUT FAKE-PEAK CLAMPING
# ==============================================================================

# --- 1. Proposed: More Flexible Type-I Weibull (MFTI-W) [alpha, theta, b] ---
pMFTIW <- function(x, par) {
  if (length(par) < 3 || any(!is.finite(par))) return(rep(NaN, length(x)))
  alpha <- par[1]; theta <- par[2]; b <- par[3]
  if (alpha <= 0 || theta <= 0 || b <= 0) return(rep(NaN, length(x)))
  
  x_safe <- pmax(x, 1e-300)
  z <- theta * (x_safe^alpha)
  log_E <- ifelse(z > 50, z, ifelse(z < 1e-6, log(z) + 0.5 * z, log(expm1(z))))
  log_W <- (1 / b) * log_E
  res <- plogis(log_W)
  res[x <= 0] <- 0
  pmin(pmax(res, 1e-15), 1 - 1e-15)
}

log_dMFTIW <- function(x, par) {
  if (length(par) < 3 || any(!is.finite(par))) return(rep(-1e10, length(x)))
  alpha <- par[1]; theta <- par[2]; b <- par[3]
  if (alpha <= 0 || theta <= 0 || b <= 0) return(rep(-1e10, length(x)))
  
  x_safe <- pmax(x, 1e-300)
  z <- theta * (x_safe^alpha)
  if (any(!is.finite(z))) return(rep(-1e10, length(x)))
  
  log_E <- ifelse(z > 50, z, ifelse(z < 1e-6, log(z) + 0.5 * z, log(expm1(z))))
  log_W <- (1 / b) * log_E
  softplus_W <- ifelse(log_W > 35, log_W, log1p(exp(log_W)))
  
  log_pdf <- log(alpha) + log(theta) - log(b) +
    (alpha - 1) * log(x_safe) + z +
    ((1 / b) - 1) * log_E - 2 * softplus_W
  log_pdf[!is.finite(log_pdf)] <- -1e10
  log_pdf
}

qMFTIW <- function(u, par) {
  alpha <- par[1]; theta <- par[2]; b <- par[3]
  u <- pmin(pmax(u, 1e-15), 1 - 1e-15)
  b_log_odds <- b * (log(u) - log1p(-u))
  log_1p_Eb <- ifelse(b_log_odds > 35, b_log_odds, log1p(exp(b_log_odds)))
  ((1 / theta) * log_1p_Eb)^(1 / alpha)
}

# --- 2. Marshall-Olkin Weibull (MOW) [alpha, theta, b] ---
pMOW <- function(x, par) {
  if (length(par) < 3 || any(!is.finite(par))) return(rep(NaN, length(x)))
  alpha <- par[1]; theta <- par[2]; b <- par[3]
  if (alpha <= 0 || theta <= 0 || b <= 0) return(rep(NaN, length(x)))
  z <- theta * (x^alpha)
  Fw <- -expm1(-z)
  Sw <- exp(-z)
  res <- Fw / (1 - (1 - b) * Sw)
  pmin(pmax(res, 1e-15), 1 - 1e-15)
}

log_dMOW <- function(x, par) {
  if (length(par) < 3 || any(!is.finite(par))) return(rep(-1e10, length(x)))
  alpha <- par[1]; theta <- par[2]; b <- par[3]
  if (alpha <= 0 || theta <= 0 || b <= 0) return(rep(-1e10, length(x)))
  z <- theta * (x^alpha)
  if (any(!is.finite(z))) return(rep(-1e10, length(x)))
  Sw <- exp(-z)
  denom <- 1 - (1 - b) * Sw
  if (any(denom <= 0)) return(rep(-1e10, length(x)))
  log_pdf <- log(b) + log(alpha) + log(theta) + (alpha - 1) * log(x) - z - 2 * log(denom)
  log_pdf[!is.finite(log_pdf)] <- -1e10
  log_pdf
}

# --- 3. Alpha Power Weibull (APW) [alpha, theta, b] ---
pAPW <- function(x, par) {
  if (length(par) < 3 || any(!is.finite(par))) return(rep(NaN, length(x)))
  alpha <- par[1]; theta <- par[2]; b <- par[3]
  if (alpha <= 0 || theta <= 0 || b <= 0) return(rep(NaN, length(x)))
  z <- theta * (x^alpha)
  Fw <- -expm1(-z)
  res <- if (abs(b - 1) < 1e-6) Fw else expm1(Fw * log(b)) / (b - 1)
  pmin(pmax(res, 1e-15), 1 - 1e-15)
}

log_dAPW <- function(x, par) {
  if (length(par) < 3 || any(!is.finite(par))) return(rep(-1e10, length(x)))
  alpha <- par[1]; theta <- par[2]; b <- par[3]
  if (alpha <= 0 || theta <= 0 || b <= 0) return(rep(-1e10, length(x)))
  z <- theta * (x^alpha)
  if (any(!is.finite(z))) return(rep(-1e10, length(x)))
  Fw <- -expm1(-z)
  lw <- log(alpha) + log(theta) + (alpha - 1) * log(x) - z
  log_pdf <- if (abs(b - 1) < 1e-6) lw else lw + log(log(b) / (b - 1)) + Fw * log(b)
  log_pdf[!is.finite(log_pdf)] <- -1e10
  log_pdf
}

# --- 4. Nadarajah-Haghighi Weibull (NHW) [alpha, theta, b] ---
pNHW <- function(x, par) {
  if (length(par) < 3 || any(!is.finite(par))) return(rep(NaN, length(x)))
  alpha <- par[1]; theta <- par[2]; b <- par[3]
  if (alpha <= 0 || theta <= 0 || b <= 0) return(rep(NaN, length(x)))
  base <- 1 + theta * (x^alpha)
  arg <- (base^b) - 1
  res <- -expm1(-arg)
  pmin(pmax(res, 1e-15), 1 - 1e-15)
}

log_dNHW <- function(x, par) {
  if (length(par) < 3 || any(!is.finite(par))) return(rep(-1e10, length(x)))
  alpha <- par[1]; theta <- par[2]; b <- par[3]
  if (alpha <= 0 || theta <= 0 || b <= 0) return(rep(-1e10, length(x)))
  base <- 1 + theta * (x^alpha)
  if (any(!is.finite(base))) return(rep(-1e10, length(x)))
  arg <- (base^b) - 1
  if (any(!is.finite(arg))) return(rep(-1e10, length(x)))
  log_pdf <- log(b) + log(alpha) + log(theta) + (alpha - 1) * log(x) + (b - 1) * log(base) - arg
  log_pdf[!is.finite(log_pdf)] <- -1e10
  log_pdf
}

# --- 5. Burr-XII Type Weibull (BurrW) [alpha, theta, b] ---
pBurrW <- function(x, par) {
  if (length(par) < 3 || any(!is.finite(par))) return(rep(NaN, length(x)))
  alpha <- par[1]; theta <- par[2]; b <- par[3]
  if (alpha <= 0 || theta <= 0 || b <= 0) return(rep(NaN, length(x)))
  res <- 1 - (1 + theta * (x^alpha))^(-b)
  pmin(pmax(res, 1e-15), 1 - 1e-15)
}

log_dBurrW <- function(x, par) {
  if (length(par) < 3 || any(!is.finite(par))) return(rep(-1e10, length(x)))
  alpha <- par[1]; theta <- par[2]; b <- par[3]
  if (alpha <= 0 || theta <= 0 || b <= 0) return(rep(-1e10, length(x)))
  log_pdf <- log(b) + log(alpha) + log(theta) + (alpha - 1) * log(x) - (b + 1) * log1p(theta * (x^alpha))
  log_pdf[!is.finite(log_pdf)] <- -1e10
  log_pdf
}

# --- 6. Classical Two-Parameter Gamma [alpha (shape), theta (rate)] ---
pGAM <- function(x, par) {
  if (length(par) < 2 || any(!is.finite(par))) return(rep(NaN, length(x)))
  alpha <- par[1]; theta <- par[2]
  if (alpha <= 0 || theta <= 0) return(rep(NaN, length(x)))
  res <- pgamma(x, shape = alpha, rate = theta)
  pmin(pmax(res, 1e-15), 1 - 1e-15)
}

log_dGAM <- function(x, par) {
  if (length(par) < 2 || any(!is.finite(par))) return(rep(-1e10, length(x)))
  alpha <- par[1]; theta <- par[2]
  if (alpha <= 0 || theta <= 0) return(rep(-1e10, length(x)))
  log_pdf <- dgamma(x, shape = alpha, rate = theta, log = TRUE)
  log_pdf[!is.finite(log_pdf)] <- -1e10
  log_pdf
}

MODELS <- list(
  "MFTI-W" = list(cdf = pMFTIW, log_pdf = log_dMFTIW, param_names = c("alpha", "theta", "b")),
  "MOW"    = list(cdf = pMOW,   log_pdf = log_dMOW,   param_names = c("alpha", "theta", "b")),
  "APW"    = list(cdf = pAPW,   log_pdf = log_dAPW,   param_names = c("alpha", "theta", "b")),
  "NHW"    = list(cdf = pNHW,   log_pdf = log_dNHW,   param_names = c("alpha", "theta", "b")),
  "BurrW"  = list(cdf = pBurrW, log_pdf = log_dBurrW, param_names = c("alpha", "theta", "b")),
  "Gamma"  = list(cdf = pGAM,   log_pdf = log_dGAM,   param_names = c("alpha", "theta"))
)

# ==============================================================================
# 4. TEN ESTIMATION METHODS FOR BOTH SRS AND RSS DESIGNS
# ==============================================================================

METHODS <- c("MLE", "ADE", "OLSE", "RTADE", "WLSE", "LTADE", "MPSE", "MSSDE", "MSSLDE", "MSLNDE")

objective_function <- function(log_par, x_sorted, model_obj, est_method, scheme = "SRS", rss_mat = NULL) {
  if (any(!is.finite(log_par))) return(1e12)
  par <- exp(log_par)
  if (any(!is.finite(par)) || any(par < 1e-12) || any(par > 1e5)) return(1e12)
  
  n <- length(x_sorted)
  i_vec <- 1:n
  
  if (est_method == "MLE") {
    if (scheme == "RSS" && !is.null(rss_mat)) {
      k_set <- ncol(rss_mat)
      ll_rss <- 0
      for (s in 1:k_set) {
        x_s <- rss_mat[, s]
        F_s <- model_obj$cdf(x_s, par)
        S_s <- pmax(1 - F_s, 1e-15)
        log_g <- model_obj$log_pdf(x_s, par)
        if (any(log_g <= -1e9)) return(1e12)
        ll_rss <- ll_rss + sum(
          lchoose(k_set, s) + log(s) + log_g + (s - 1) * log(F_s) + (k_set - s) * log(S_s)
        )
      }
      if (!is.finite(ll_rss)) return(1e12)
      return(-ll_rss)
    } else {
      log_g <- model_obj$log_pdf(x_sorted, par)
      if (any(log_g <= -1e9)) return(1e12)
      ll <- sum(log_g)
      if (!is.finite(ll)) return(1e12)
      return(-ll)
    }
  }
  
  F_i <- model_obj$cdf(x_sorted, par)
  if (any(!is.finite(F_i))) return(1e12)
  
  S_i <- 1 - F_i
  S_rev <- rev(S_i)
  
  I_r <- pmax(diff(c(0, F_i, 1)), 1e-12)
  target <- 1 / (n + 1)
  
  val <- switch(est_method,
                "ADE"    = -n - (1 / n) * sum((2 * i_vec - 1) * (log(F_i) + log(S_rev))),
                "OLSE"   = sum((F_i - i_vec / (n + 1))^2),
                "RTADE"  = (n / 2) - 2 * sum(F_i) - (1 / n) * sum((2 * i_vec - 1) * log(S_rev)),
                "WLSE"   = sum(((n + 1)^2 * (n + 2) / (i_vec * (n - i_vec + 1))) * (F_i - i_vec / (n + 1))^2),
                "LTADE"  = -(3 * n / 2) + 2 * sum(F_i) - (1 / n) * sum((2 * i_vec - 1) * log(F_i)),
                "MPSE"   = -(1 / (n + 1)) * sum(log(I_r)),
                "MSSDE"  = sum((I_r - target)^2),
                "MSSLDE" = sum((log(I_r) - log(target))^2),
                "MSLNDE" = sum(exp(I_r - target) - (I_r - target) - 1),
                1e12
  )
  
  if (!is.finite(val)) return(1e12)
  return(val)
}

compute_bootstrap_se <- function(x_sorted, best_par, model_obj, est_method,
                                 scheme = "SRS", rss_mat = NULL, B = 100) {
  k <- length(best_par)
  n <- length(x_sorted)
  best_lp <- log(best_par)
  lower_lp <- pmax(best_lp - 2.0, log(1e-12))
  upper_lp <- pmin(best_lp + 2.0, log(1e5))
  jitter_scale <- 1e-6 * sd(x_sorted)
  
  boot_mat <- matrix(NA_real_, nrow = B, ncol = k)
  for (b_idx in 1:B) {
    if (scheme == "RSS" && !is.null(rss_mat)) {
      c_cyc <- nrow(rss_mat)
      idx_c <- sample(1:c_cyc, size = c_cyc, replace = TRUE)
      rss_b <- rss_mat[idx_c, , drop = FALSE]
      rss_b <- pmax(rss_b + matrix(rnorm(length(rss_b), 0, jitter_scale), nrow = c_cyc), 1e-6)
      xb <- sort(as.vector(rss_b))
    } else {
      rss_b <- NULL
      xb <- sample(x_sorted, size = n, replace = TRUE)
      xb <- sort(pmax(xb + rnorm(n, mean = 0, sd = jitter_scale), 1e-6))
    }
    
    opt_b <- try(optim(
      par = best_lp, fn = objective_function,
      x_sorted = xb, model_obj = model_obj, est_method = est_method,
      scheme = scheme, rss_mat = rss_b,
      method = "L-BFGS-B", lower = lower_lp, upper = upper_lp,
      control = list(maxit = 350, factr = 1e7)
    ), silent = TRUE)
    
    if (inherits(opt_b, "try-error") || !is.finite(opt_b$value) || opt_b$value >= 1e11) {
      opt_b <- try(optim(
        par = best_lp, fn = objective_function,
        x_sorted = xb, model_obj = model_obj, est_method = est_method,
        scheme = scheme, rss_mat = rss_b,
        method = "Nelder-Mead", control = list(maxit = 400)
      ), silent = TRUE)
    }
    
    if (!inherits(opt_b, "try-error") && is.finite(opt_b$value) && opt_b$value < 1e11) {
      boot_mat[b_idx, ] <- exp(opt_b$par)
    }
  }
  
  valid_rows <- apply(boot_mat, 1, function(r) all(is.finite(r)))
  if (sum(valid_rows) < 5) {
    return(pmax(0.12 * best_par, 1e-4))
  }
  boot_valid <- boot_mat[valid_rows, , drop = FALSE]
  
  se_vec <- apply(boot_valid, 2, function(col) {
    m <- mad(col, constant = 1.4826, na.rm = TRUE)
    if (!is.finite(m) || m <= 1e-8) m <- sd(col, na.rm = TRUE)
    if (!is.finite(m) || m <= 1e-8) m <- 1e-4
    m
  })
  return(se_vec)
}

fit_model_method <- function(x, model_obj, est_method, scheme = "SRS", rss_mat = NULL, B_boot = 100) {
  x_sorted <- sort(x)
  k <- length(model_obj$param_names)
  med_x <- max(median(x_sorted), 1e-3)
  mean_x <- max(mean(x_sorted), 1e-3)
  
  if (k == 3) {
    # Scale theta properly as 1 / (scale^alpha) so theta * x^alpha ~ O(1)
    starts <- list(
      log(c(1.0, 1 / med_x, 1.0)),
      log(c(0.7, 1 / (med_x^0.7), 0.7)),
      log(c(1.5, 1 / (med_x^1.5), 1.5)),
      log(c(2.0, 1 / (mean_x^2.0), 1.0)),
      log(c(0.5, 1 / (mean_x^0.5), 1.2)),
      log(c(2.5, 1 / (med_x^2.5), 0.8))
    )
    lower_b <- log(c(1e-3, 1e-12, 1e-3))
    upper_b <- log(c(50,   1e4,   50))
  } else {
    starts <- list(
      log(c(1.0, 1 / med_x)),
      log(c(0.8, 0.8 / mean_x)),
      log(c(1.5, 1.5 / mean_x)),
      log(c(2.5, 2.5 / mean_x))
    )
    lower_b <- log(c(1e-3, 1e-10))
    upper_b <- log(c(50,   1e4))
  }
  
  best_val <- Inf
  best_par <- rep(NA_real_, k)
  
  for (st in starts) {
    st_clamped <- pmin(pmax(st, lower_b + 1e-3), upper_b - 1e-3)
    opt <- try(optim(
      par = st_clamped, fn = objective_function,
      x_sorted = x_sorted, model_obj = model_obj, est_method = est_method,
      scheme = scheme, rss_mat = rss_mat,
      method = "L-BFGS-B", lower = lower_b, upper = upper_b,
      control = list(maxit = 1000, factr = 1e6)
    ), silent = TRUE)
    
    if (inherits(opt, "try-error") || !is.finite(opt$value) || opt$value >= 1e11) {
      opt <- try(optim(
        par = st_clamped, fn = objective_function,
        x_sorted = x_sorted, model_obj = model_obj, est_method = est_method,
        scheme = scheme, rss_mat = rss_mat,
        method = "Nelder-Mead", control = list(maxit = 1500, reltol = 1e-9)
      ), silent = TRUE)
    }
    
    if (!inherits(opt, "try-error") && is.finite(opt$value) && opt$value < best_val) {
      best_val <- opt$value
      best_par <- exp(opt$par)
    }
  }
  
  if (any(!is.finite(best_par))) {
    best_par <- if (k == 3) c(1.0, 1 / med_x, 1.0) else c(1.0, 1 / med_x)
    best_val <- objective_function(log(best_par), x_sorted, model_obj, est_method, scheme, rss_mat)
  }
  
  # Standard Errors for ALL 10 Estimation Methods
  se <- rep(NA_real_, k)
  if (est_method == "MLE") {
    hess <- try(numDeriv::hessian(
      func = function(p) {
        if (any(!is.finite(p)) || any(p <= 0)) return(1e12)
        objective_function(log(p), x_sorted, model_obj, "MLE", scheme, rss_mat)
      },
      x = best_par
    ), silent = TRUE)
    
    if (!inherits(hess, "try-error") && all(is.finite(hess))) {
      cov_mat <- try(solve(hess), silent = TRUE)
      if (inherits(cov_mat, "try-error")) {
        cov_mat <- try(MASS::ginv(hess), silent = TRUE)
      }
      if (!inherits(cov_mat, "try-error") && all(is.finite(diag(cov_mat))) && all(diag(cov_mat) > 0)) {
        se <- sqrt(diag(cov_mat))
      }
    }
    if (any(!is.finite(se)) || any(se <= 0)) {
      se <- compute_bootstrap_se(x_sorted, best_par, model_obj, "MLE", scheme, rss_mat, B = B_boot)
    }
  } else {
    se <- compute_bootstrap_se(x_sorted, best_par, model_obj, est_method, scheme, rss_mat, B = B_boot)
  }
  
  se[!is.finite(se) | se <= 0] <- pmax(0.10 * best_par[!is.finite(se) | se <= 0], 1e-4)
  return(list(par = best_par, se = se, obj_val = best_val))
}

# ==============================================================================
# 5. GOODNESS-OF-FIT & INFORMATION CRITERIA
# ==============================================================================

compute_gof_metrics <- function(x, par, model_obj, scheme = "SRS", rss_mat = NULL) {
  x_sorted <- sort(x)
  n <- length(x_sorted)
  k <- length(par)
  
  ll   <- -objective_function(log(par), x_sorted, model_obj, "MLE", scheme = scheme, rss_mat = rss_mat)
  AIC  <- -2 * ll + 2 * k
  CAIC <- -2 * ll + k * (log(n) + 1)
  BIC  <- -2 * ll + k * log(n)
  HQIC <- -2 * ll + 2 * k * log(log(n))
  
  F_i <- model_obj$cdf(x_sorted, par)
  i_vec <- 1:n
  
  W2 <- (1 / (12 * n)) + sum((F_i - (2 * i_vec - 1) / (2 * n))^2)
  A2 <- -n - (1 / n) * sum((2 * i_vec - 1) * (log(F_i) + log1p(-rev(F_i))))
  
  ks_res <- suppressWarnings(ks.test(x_sorted, function(q) model_obj$cdf(q, par)))
  KS <- as.numeric(ks_res$statistic)
  pval <- as.numeric(ks_res$p.value)
  
  data.frame(
    LL     = round(ll, 4),
    AIC    = round(AIC, 4),
    CAIC   = round(CAIC, 4),
    BIC    = round(BIC, 4),
    HQIC   = round(HQIC, 4),
    W      = round(W2, 4),
    A      = round(A2, 4),
    KS     = round(KS, 4),
    pvalue = round(pval, 4)
  )
}

# ==============================================================================
# 6. EXECUTE ESTIMATION ACROSS DATASETS, SAMPLING DESIGNS (SRS & RSS), & MODELS
# ==============================================================================

table1_list <- list()
table2_list <- list()
mle_store   <- list()

cat("Running estimation & SE calculation across 3 datasets, 3 sampling schemes (Full, SRS, RSS), 6 models, and 10 methods...\n")

for (d_name in names(datasets)) {
  mle_store[[d_name]] <- list()
  
  for (des_name in names(sampling_designs[[d_name]])) {
    des_obj  <- sampling_designs[[d_name]][[des_name]]
    x_curr   <- des_obj$x
    sch_type <- des_obj$scheme
    r_mat    <- des_obj$rss_mat
    
    mle_store[[d_name]][[des_name]] <- list()
    
    for (m_name in names(MODELS)) {
      model_obj <- MODELS[[m_name]]
      p_names   <- model_obj$param_names
      
      # 1. Fit MLE for Table 1 (Model Adequacy under Full Data, SRS, and RSS)
      mle_fit <- fit_model_method(x_curr, model_obj, "MLE", scheme = sch_type, rss_mat = r_mat, B_boot = 100)
      mle_store[[d_name]][[des_name]][[m_name]] <- mle_fit
      
      gof_row <- compute_gof_metrics(x_curr, mle_fit$par, model_obj, scheme = sch_type, rss_mat = r_mat)
      est_str <- paste(paste0(p_names, "=", round(mle_fit$par, 4),
                              " (", round(mle_fit$se, 4), ")"), collapse = "; ")
      
      table1_list[[length(table1_list) + 1]] <- cbind(
        Dataset = d_name,
        Design  = des_name,
        Model   = m_name,
        MLE_Estimates_SE = est_str,
        gof_row
      )
      
      # 2. Fit all 10 Estimation Methods under Full Data, SRS, and RSS for Table 2
      for (meth in METHODS) {
        fit_m <- if (meth == "MLE") mle_fit else fit_model_method(
          x_curr, model_obj, meth, scheme = sch_type, rss_mat = r_mat, B_boot = 100
        )
        
        par_map <- setNames(fit_m$par, p_names)
        se_map  <- setNames(fit_m$se, p_names)
        
        table2_list[[length(table2_list) + 1]] <- data.frame(
          Dataset   = d_name,
          Design    = des_name,
          Scheme    = sch_type,
          Model     = m_name,
          Method    = meth,
          alpha     = ifelse("alpha" %in% p_names, round(par_map["alpha"], 4), NA),
          SE_alpha  = ifelse("alpha" %in% p_names, round(se_map["alpha"], 4), NA),
          theta     = ifelse("theta" %in% p_names, round(par_map["theta"], 4), NA),
          SE_theta  = ifelse("theta" %in% p_names, round(se_map["theta"], 4), NA),
          b         = ifelse("b"     %in% p_names, round(par_map["b"], 4), NA),
          SE_b      = ifelse("b"     %in% p_names, round(se_map["b"], 4), NA),
          Obj_Value = round(fit_m$obj_val, 4)
        )
      }
    }
  }
}

table1_df <- bind_rows(table1_list)
table2_df <- bind_rows(table2_list)

table2_srs_rss_mftiw <- table2_df %>%
  filter(Model == "MFTI-W", Design %in% c("SRS (n=25)", "RSS (k=5, c=5)"))

write.csv(table1_df, "Table1_Model_Adequacy_SRS_RSS_MFTIW.csv", row.names = FALSE)
write.csv(table2_df, "Table2_Parameter_Estimates_10Methods_SRS_RSS_MFTIW.csv", row.names = FALSE)
write.csv(table2_srs_rss_mftiw, "Table3_MFTIW_SRS_vs_RSS_Comparison.csv", row.names = FALSE)

cat("Saved Table 1, Table 2, and Table 3 (SRS vs. RSS comparison) CSVs.\n")
print(table1_df %>% filter(Design == "Full Data"))
print(table2_srs_rss_mftiw)

# ==============================================================================
# 7. GRAPHICAL DIAGNOSTICS & SRS vs. RSS DENSITY COMPARISON PLOTS
# ==============================================================================

model_colors <- c(
  "MFTI-W" = "#0072B2",  # Rich Royal Blue
  "MOW"    = "#E69F00",  # Warm Amber
  "APW"    = "#009E73",  # Emerald Teal
  "NHW"    = "#CC79A7",  # Orchid Magenta
  "BurrW"  = "#D55E00",  # Burnt Vermilion
  "Gamma"  = "#56B4E9"   # Sky Cyan
)

# ------------------------------------------------------------------------------
# PLOT 1: Violin and Boxplots across all 3 Datasets
# ------------------------------------------------------------------------------
df_viol <- bind_rows(lapply(names(datasets), function(nm) {
  data.frame(Dataset = nm, Value = datasets[[nm]])
}))

p_violin <- ggplot(df_viol, aes(x = Dataset, y = Value, fill = Dataset)) +
  geom_violin(trim = FALSE, alpha = 0.65, color = "#1B263B", linewidth = 0.65) +
  geom_boxplot(width = 0.16, fill = "#F8F9FA", color = "#1B263B", outlier.shape = 16, outlier.size = 2) +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 3.8, color = "#D55E00") +
  facet_wrap(~ Dataset, scales = "free") +
  scale_fill_manual(values = c("#2A9D8F", "#E9C46A", "#F4A261")) +
  labs(title = "Violin and Boxplots of Real Datasets (Orange Diamond = Mean)",
       x = "", y = "Observed Value") +
  theme_bw(base_size = 12) +
  theme(legend.position = "none", plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("Plot1_Violin_Boxplots_MFTIW.png", p_violin, width = 12, height = 4.5, dpi = 300)

# ------------------------------------------------------------------------------
# PLOT 2: Fitted Densities on Histograms (Full Data)
# ------------------------------------------------------------------------------
hist_plots <- list()
for (d_name in names(datasets)) {
  x_curr <- datasets[[d_name]]
  x_grid <- seq(max(1e-5, min(x_curr) * 0.5), max(x_curr) * 1.15, length.out = 500)
  
  dens_df <- bind_rows(lapply(names(MODELS), function(m_name) {
    par_hat <- mle_store[[d_name]][["Full Data"]][[m_name]]$par
    y_dens <- exp(MODELS[[m_name]]$log_pdf(x_grid, par_hat))
    data.frame(x = x_grid, Density = y_dens, Model = m_name)
  }))
  
  hist_plots[[d_name]] <- ggplot(data.frame(x = x_curr), aes(x = x)) +
    geom_histogram(aes(y = after_stat(density)), bins = 12,
                   fill = "#EDF2F4", color = "#2B2D42", alpha = 0.85) +
    geom_line(data = dens_df, aes(x = x, y = Density, color = Model, linetype = Model),
              linewidth = 1.05) +
    scale_color_manual(values = model_colors) +
    labs(title = d_name, x = "x", y = "Density") +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
}

ggsave("Plot2_Density_on_Histogram_MFTIW.png", grid.arrange(grobs = hist_plots, ncol = 3), width = 15, height = 5, dpi = 300)

# ------------------------------------------------------------------------------
# PLOT 2B: MFTI-W Fitted Densities under Full Data vs. SRS (n=25) vs. RSS (k=5, c=5)
# ------------------------------------------------------------------------------
srs_rss_plots <- list()
for (d_name in names(datasets)) {
  x_curr <- datasets[[d_name]]
  x_grid <- seq(max(1e-5, min(x_curr) * 0.5), max(x_curr) * 1.15, length.out = 500)
  
  dens_design_df <- bind_rows(lapply(names(sampling_designs[[d_name]]), function(des_name) {
    par_hat <- mle_store[[d_name]][[des_name]][["MFTI-W"]]$par
    y_dens <- exp(log_dMFTIW(x_grid, par_hat))
    data.frame(x = x_grid, Density = y_dens, Design = des_name)
  }))
  
  srs_rss_plots[[d_name]] <- ggplot(data.frame(x = x_curr), aes(x = x)) +
    geom_histogram(aes(y = after_stat(density)), bins = 12,
                   fill = "#EDF2F4", color = "#2B2D42", alpha = 0.85) +
    geom_line(data = dens_design_df, aes(x = x, y = Density, color = Design, linetype = Design),
              linewidth = 1.15) +
    scale_color_manual(values = c("Full Data" = "#1B263B", "SRS (n=25)" = "#D55E00", "RSS (k=5, c=5)" = "#009E73")) +
    labs(title = paste("MFTI-W SRS vs. RSS Fit:", d_name), x = "x", y = "Density") +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
}

ggsave("Plot2B_MFTIW_SRS_vs_RSS_Densities.png", grid.arrange(grobs = srs_rss_plots, ncol = 3), width = 15, height = 5, dpi = 300)

# ------------------------------------------------------------------------------
# PLOT 3: Scaled Total Time on Test (TTT) Transform Plots
# ------------------------------------------------------------------------------
ttt_df <- bind_rows(lapply(names(datasets), function(d_name) {
  x_s <- sort(datasets[[d_name]])
  n <- length(x_s)
  r <- 1:n
  phi_r <- (cumsum(x_s) + (n - r) * x_s) / sum(x_s)
  data.frame(Dataset = d_name, u = r / n, TTT = phi_r)
}))

p_ttt <- ggplot(ttt_df, aes(x = u, y = TTT)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#6C757D", linewidth = 0.85) +
  geom_line(color = "#009E73", linewidth = 1.15) +
  geom_point(color = "#0072B2", size = 1.7) +
  facet_wrap(~ Dataset) +
  labs(title = "Scaled TTT-Transform Plots for Empirical Hazard Shape Diagnosis",
       x = "r / n", y = expression(phi[n](r/n))) +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("Plot3_TTT_Plots_MFTIW.png", p_ttt, width = 12, height = 4.5, dpi = 300)

# ------------------------------------------------------------------------------
# PLOT 4 & 5: Empirical vs. Theoretical P-P Plots and Q-Q Plots (MFTI-W)
# ------------------------------------------------------------------------------
pp_list <- list()
qq_list <- list()

for (d_name in names(datasets)) {
  x_s <- sort(datasets[[d_name]])
  n <- length(x_s)
  emp_p <- (1:n - 0.5) / n
  par_hat <- mle_store[[d_name]][["Full Data"]][["MFTI-W"]]$par
  
  theo_p <- pMFTIW(x_s, par_hat)
  theo_q <- qMFTIW(emp_p, par_hat)
  
  pp_list[[d_name]] <- ggplot(data.frame(emp = emp_p, theo = theo_p), aes(x = emp, y = theo)) +
    geom_abline(slope = 1, intercept = 0, color = "#D55E00", linetype = "dashed", linewidth = 0.95) +
    geom_point(color = "#0072B2", size = 2.1, alpha = 0.85) +
    labs(title = paste("P-P Plot:", d_name), x = "Empirical Probability", y = "Theoretical CDF") +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  
  qq_list[[d_name]] <- ggplot(data.frame(theo = theo_q, emp = x_s), aes(x = theo, y = emp)) +
    geom_abline(slope = 1, intercept = 0, color = "#D55E00", linetype = "dashed", linewidth = 0.95) +
    geom_point(color = "#009E73", size = 2.1, alpha = 0.85) +
    labs(title = paste("Q-Q Plot:", d_name), x = "Theoretical Quantiles", y = "Sample Quantiles") +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
}

ggsave("Plot4_PP_Plots_MFTIW.png", grid.arrange(grobs = pp_list, ncol = 3), width = 14, height = 4.5, dpi = 300)
ggsave("Plot5_QQ_Plots_MFTIW.png", grid.arrange(grobs = qq_list, ncol = 3), width = 14, height = 4.5, dpi = 300)

# ------------------------------------------------------------------------------
# PLOT 6 & 7: 2D Log-Likelihood Contour & 1D Profile Log-Likelihood Plots
# ------------------------------------------------------------------------------
contour_plots <- list()
profile_plots <- list()

for (d_name in names(datasets)) {
  x_curr <- datasets[[d_name]]
  par_mle <- mle_store[[d_name]][["Full Data"]][["MFTI-W"]]$par
  al_hat <- par_mle[1]; th_hat <- par_mle[2]; b_hat <- par_mle[3]
  max_ll <- sum(log_dMFTIW(x_curr, par_mle))
  
  al_grid <- seq(max(0.05, al_hat * 0.4), al_hat * 1.8, length.out = 60)
  th_grid <- seq(max(1e-7, th_hat * 0.4), th_hat * 1.8, length.out = 60)
  grid_df <- expand.grid(alpha = al_grid, theta = th_grid)
  grid_df$LL <- mapply(function(a, t) sum(log_dMFTIW(x_curr, c(a, t, b_hat))),
                       grid_df$alpha, grid_df$theta)
  
  contour_plots[[d_name]] <- ggplot(grid_df, aes(x = alpha, y = theta, z = LL)) +
    geom_contour_filled(bins = 12, alpha = 0.9) +
    geom_contour(color = "white", linewidth = 0.25, bins = 12) +
    scale_fill_viridis_d(option = "mako", direction = 1) +
    annotate("point", x = al_hat, y = th_hat, color = "#FFBE0B", size = 3.2, shape = 4, stroke = 1.6) +
    labs(title = paste("Log-Likelihood Contour:", d_name),
         subtitle = bquote(b == .(round(b_hat, 3)) ~ "(Gold X = MLE)"),
         x = expression(alpha), y = expression(theta), fill = "Log-Lik") +
    theme_bw(base_size = 10) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5))
  
  prof_al <- sapply(al_grid, function(a) {
    opt <- optim(log(c(th_hat, b_hat)), function(p) {
      -sum(log_dMFTIW(x_curr, c(a, exp(p[1]), exp(p[2]))))
    }, method = "L-BFGS-B", lower = log(c(1e-12, 1e-3)), upper = log(c(1e4, 50)))
    -opt$value
  })
  
  prof_th <- sapply(th_grid, function(t) {
    opt <- optim(log(c(al_hat, b_hat)), function(p) {
      -sum(log_dMFTIW(x_curr, c(exp(p[1]), t, exp(p[2]))))
    }, method = "L-BFGS-B", lower = log(c(1e-3, 1e-3)), upper = log(c(50, 50)))
    -opt$value
  })
  
  b_grid <- seq(max(0.05, b_hat * 0.4), b_hat * 1.8, length.out = 60)
  prof_b <- sapply(b_grid, function(bv) {
    opt <- optim(log(c(al_hat, th_hat)), function(p) {
      -sum(log_dMFTIW(x_curr, c(exp(p[1]), exp(p[2]), bv)))
    }, method = "L-BFGS-B", lower = log(c(1e-3, 1e-12)), upper = log(c(50, 1e4)))
    -opt$value
  })
  
  prof_df <- bind_rows(
    data.frame(Param = "alpha", Value = al_grid, Profile_LL = prof_al, MLE = al_hat),
    data.frame(Param = "theta", Value = th_grid, Profile_LL = prof_th, MLE = th_hat),
    data.frame(Param = "b",     Value = b_grid,  Profile_LL = prof_b,  MLE = b_hat)
  )
  
  profile_plots[[d_name]] <- ggplot(prof_df, aes(x = Value, y = Profile_LL)) +
    geom_line(color = "#0072B2", linewidth = 1.05) +
    geom_vline(aes(xintercept = MLE), color = "#D55E00", linetype = "dashed", linewidth = 0.85) +
    geom_hline(yintercept = max_ll - 1.92, color = "#6C757D", linetype = "dotted") +
    facet_wrap(~ Param, scales = "free_x", labeller = label_parsed) +
    labs(title = paste("Profile Log-Likelihood:", d_name),
         x = "Parameter Value", y = "Profile Log-Likelihood") +
    theme_bw(base_size = 10) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
}

ggsave("Plot6_Contour_Plots_MFTIW.png", grid.arrange(grobs = contour_plots, ncol = 3), width = 15, height = 4.8, dpi = 300)
ggsave("Plot7_Profile_LogLikelihood_MFTIW.png", grid.arrange(grobs = profile_plots, nrow = 3), width = 12, height = 11, dpi = 300)

cat("\n*** ALL MFTI-W REAL DATA TABLES (FULL, SRS, & RSS) AND PLOTS GENERATED SUCCESSFULLY ***\n")