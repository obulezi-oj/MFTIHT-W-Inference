setwd("C:\\Users\\Dr. O. J. Obulezi\\Documents\\R projects\\MFTIHT-W")

library(dplyr)
library(tidyr)
library(ggplot2)
library(parallel)
library(doParallel)
library(foreach)

options(warn = -1)
rm(list = ls())
set.seed(42)


pMFTIW <- function(x, alpha, theta, b) {
  x_safe <- pmax(x, 1e-300)
  z <- pmin(theta * (x_safe^alpha), 700)
  E <- pmax(expm1(z), 1e-300)
  log_W <- (1 / b) * log(E)
  # plogis(log_W) == exp(log_W) / (1 + exp(log_W)) without overflow
  F_val <- plogis(log_W)
  F_val[x <= 0] <- 0
  pmax(pmin(F_val, 1 - 1e-12), 1e-12)
}

dMFTIW <- function(x, alpha, theta, b) {
  x_safe <- pmax(x, 1e-300)
  z <- pmin(theta * (x_safe^alpha), 700)
  E <- pmax(expm1(z), 1e-300)
  log_E <- ifelse(z < 1e-6, log(z) + 0.5 * z, log(E))
  log_W <- (1 / b) * log_E
  
  log_pdf <- log(alpha) + log(theta) - log(b) +
    (alpha - 1) * log(x_safe) +
    z +
    ((1 / b) - 1) * log_E -
    2 * ifelse(log_W > 35, log_W, log1p(exp(pmin(log_W, 700))))
  
  pdf_val <- exp(log_pdf)
  pdf_val[x <= 0 | !is.finite(pdf_val) | pdf_val <= 0] <- 1e-300
  pdf_val
}

# Exact closed-form quantile function for MFTI-W:
# u = W / (1 + W) => W = u / (1 - u) => exp(theta * x^alpha) - 1 = (u / (1 - u))^b
# => x = [ (1 / theta) * log(1 + (u / (1 - u))^b) ]^(1 / alpha)
qMFTIW <- function(u, alpha, theta, b) {
  u <- pmax(pmin(u, 1 - 1e-12), 1e-12)
  log_odds <- log(u) - log1p(-u)
  b_log_odds <- b * log_odds
  # log(1 + exp(b_log_odds)) computed safely via log1p / softplus
  log_1p_Eb <- ifelse(b_log_odds > 35, b_log_odds, log1p(exp(b_log_odds)))
  ((1 / theta) * log_1p_Eb)^(1 / alpha)
}

# ------------------------------------------------------------------------------
# 2. SAMPLING GENERATORS (RSS & SRS)
# ------------------------------------------------------------------------------

rg_rss_MFTIW <- function(k, c, alpha, theta, b) {
  rss_matrix <- matrix(NA_real_, nrow = c, ncol = k)
  for (i in seq_len(c)) {
    y_sorted <- sort(qMFTIW(runif(k), alpha, theta, b))
    rss_matrix[i, ] <- y_sorted
  }
  vec <- as.vector(rss_matrix)
  list(matrix = rss_matrix, vector = vec, y_sorted = sort(vec[vec > 0]))
}

rg_srs_MFTIW <- function(n, alpha, theta, b) {
  vec <- qMFTIW(runif(n), alpha, theta, b)
  list(matrix = matrix(vec, nrow = 1), vector = vec, y_sorted = sort(vec[vec > 0]))
}

# ------------------------------------------------------------------------------
# 3. NUMERICALLY STABLE OBJECTIVE EVALUATOR (10 ESTIMATORS, RSS & SRS)
# ------------------------------------------------------------------------------

EST_COLS <- c("MLE", "ADE", "OLSE", "RTADE", "WLSE", 
              "LTADE", "MPSE", "MSSDE", "MSSLDE", "MSLNDE")

# Prevents overflow and catastrophic cancellation in [exp(theta * x^alpha) - 1]^(1/b)
compute_stable_terms <- function(x, alpha, theta, b) {
  x_safe <- pmax(x, 1e-300)
  log_x <- log(x_safe)
  z <- pmin(theta * exp(alpha * log_x), 700)
  E <- pmax(expm1(z), 1e-300)
  log_E <- ifelse(z < 1e-6, log(z) + 0.5 * z, log(E))
  log_W <- (1 / b) * log_E
  softplus_W <- ifelse(log_W > 35, log_W, log1p(exp(pmin(log_W, 700))))
  list(log_x = log_x, z = z, log_E = log_E, log_W = log_W, softplus_W = softplus_W)
}

eval_single_obj <- function(par, sim_data, scheme, m_name) {
  alpha <- par[1]
  theta <- par[2]
  b     <- par[3]
  eps   <- 1e-12
  
  if (any(!is.finite(par)) || alpha <= 0 || theta <= 0 || b <= 0) return(1e10)
  
  # 1. MLE (Exact Order-Statistic Log-Likelihood for RSS vs. Standard for SRS)
  if (m_name == "MLE") {
    if (scheme == "RSS") {
      mat   <- sim_data$matrix
      c_val <- nrow(mat)
      k_val <- ncol(mat)
      
      tm <- compute_stable_terms(mat, alpha, theta, b)
      F_mat <- pmax(pmin(plogis(tm$log_W), 1 - eps), eps)
      
      log_f_mat <- log(alpha) + log(theta) - log(b) +
        (alpha - 1) * tm$log_x +
        tm$z +
        ((1 / b) - 1) * tm$log_E -
        2 * tm$softplus_W
      
      s_seq <- seq_len(k_val)
      log_comb <- lfactorial(k_val) - lfactorial(s_seq - 1) - lfactorial(k_val - s_seq)
      
      s_mat  <- matrix(s_seq - 1, nrow = c_val, ncol = k_val, byrow = TRUE)
      ks_mat <- matrix(k_val - s_seq, nrow = c_val, ncol = k_val, byrow = TRUE)
      
      ll <- c_val * sum(log_comb) +
        sum(s_mat * log(F_mat) + ks_mat * log1p(-F_mat) + log_f_mat)
      return(if (is.finite(ll)) -ll else 1e10)
    } else {
      y_s <- sim_data$y_sorted
      n   <- length(y_s)
      tm  <- compute_stable_terms(y_s, alpha, theta, b)
      
      ll <- n * (log(alpha) + log(theta) - log(b)) +
        (alpha - 1) * sum(tm$log_x) +
        sum(tm$z) +
        ((1 / b) - 1) * sum(tm$log_E) -
        2 * sum(tm$softplus_W)
      return(if (is.finite(ll)) -ll else 1e10)
    }
  }
  
  # Shared ordered sample & CDF values for all other 9 estimators
  y_s <- sim_data$y_sorted
  n   <- length(y_s)
  tm  <- compute_stable_terms(y_s, alpha, theta, b)
  F_i <- pmax(pmin(plogis(tm$log_W), 1 - eps), eps)
  
  # Group A: CDF-based Estimators (2 through 6)
  if (m_name %in% c("ADE", "OLSE", "RTADE", "WLSE", "LTADE")) {
    i <- seq_len(n)
    if (m_name == "ADE") {
      S_rev <- pmax(1 - rev(F_i), eps)
      return(-n - (1 / n) * sum((2 * i - 1) * (log(F_i) + log(S_rev))))
    }
    if (m_name == "OLSE") {
      return(sum((F_i - i / (n + 1))^2))
    }
    if (m_name == "RTADE") {
      S_rev <- pmax(1 - rev(F_i), eps)
      return(n / 2 - 2 * sum(F_i) - (1 / n) * sum((2 * i - 1) * log(S_rev)))
    }
    if (m_name == "WLSE") {
      w_i <- ((n + 1)^2 * (n + 2)) / (i * (n - i + 1))
      return(sum(w_i * (F_i - i / (n + 1))^2))
    }
    if (m_name == "LTADE") {
      return(-3 * n / 2 + 2 * sum(F_i) - (1 / n) * sum((2 * i - 1) * log(F_i)))
    }
  }
  
  # Group B: Vectorized Spacing-based Estimators (7 through 10)
  I_i <- pmax(diff(c(0, F_i, 1)), eps)
  target_sp <- 1 / (n + 1)
  
  if (m_name == "MPSE")   return(-(1 / (n + 1)) * sum(log(I_i)))
  if (m_name == "MSSDE")  return(sum((I_i - target_sp)^2))
  if (m_name == "MSSLDE") return(sum((log(I_i) - log(target_sp))^2))
  if (m_name == "MSLNDE") {
    diff_sp <- I_i - target_sp
    return(sum(expm1(diff_sp) - diff_sp))
  }
  
  1e10
}

# ------------------------------------------------------------------------------
# 4. UNBIASED SINGLE-SEED L-BFGS-B OPTIMIZER (WIDE BOUNDS, NO SELECTION BIAS)
# ------------------------------------------------------------------------------

fit_estimator <- function(m_name, sim_data, scheme, start_par) {
  lower_b <- c(0.01, 0.01, 0.01)
  upper_b <- c(100.0, 100.0, 100.0)
  
  fn_obj <- function(par) {
    res <- eval_single_obj(par, sim_data, scheme, m_name)
    if (!is.finite(res)) 1e10 else res
  }
  
  opt <- try(optim(par = start_par,
                   fn = fn_obj,
                   method = "L-BFGS-B",
                   lower = lower_b,
                   upper = upper_b,
                   control = list(maxit = 1000, factr = 1e7)), silent = TRUE)
  
  if (!inherits(opt, "try-error") && is.finite(opt$value) && all(is.finite(opt$par))) {
    return(opt$par)
  }
  
  # Derivative-free Nelder-Mead fallback on log-scale if L-BFGS-B errors
  fn_log <- function(lpar) {
    p <- exp(lpar)
    if (any(p < lower_b) || any(p > upper_b)) return(1e10)
    fn_obj(p)
  }
  
  opt_nm <- try(optim(par = log(start_par),
                      fn = fn_log,
                      method = "Nelder-Mead",
                      control = list(maxit = 1500, reltol = 1e-6)), silent = TRUE)
  
  if (!inherits(opt_nm, "try-error") && is.finite(opt_nm$value)) {
    p_nm <- exp(opt_nm$par)
    if (all(is.finite(p_nm))) return(p_nm)
  }
  
  c(NA_real_, NA_real_, NA_real_)
}

# ------------------------------------------------------------------------------
# 5. MONTE CARLO SIMULATION CONFIGURATION (RSS vs. SRS, D = 500)
# ------------------------------------------------------------------------------

TRUE_ALPHA <- 2.0
TRUE_THETA <- 1.5
TRUE_B     <- 1.05
TRUE_PAR   <- c(TRUE_ALPHA, TRUE_THETA, TRUE_B)

SAMPLE_CONFIGS <- list(
  list(scheme = "RSS", k = 3, c = 5,   n = 15,  label = "RSS(k=3,c=5)"),
  list(scheme = "SRS", k = 1, c = 15,  n = 15,  label = "SRS(n=15)"),
  list(scheme = "RSS", k = 5, c = 5,   n = 25,  label = "RSS(k=5,c=5)"),
  list(scheme = "SRS", k = 1, c = 25,  n = 25,  label = "SRS(n=25)"),
  list(scheme = "RSS", k = 5, c = 10,  n = 50,  label = "RSS(k=5,c=10)"),
  list(scheme = "SRS", k = 1, c = 50,  n = 50,  label = "SRS(n=50)"),
  list(scheme = "RSS", k = 5, c = 20,  n = 100, label = "RSS(k=5,c=20)"),
  list(scheme = "SRS", k = 1, c = 100, n = 100, label = "SRS(n=100)")
)

D <- 500  # 500 replications to eliminate Monte Carlo sawtooth noise
METRIC_LABELS <- c("|Bias|(alpha)", "MSE(alpha)", "MRE(alpha)", 
                   "|Bias|(theta)", "MSE(theta)", "MRE(theta)", 
                   "|Bias|(b)",     "MSE(b)",     "MRE(b)", 
                   "D_abs", "D_max")

# Parallel Processing Setup
num_cores <- max(1, detectCores() - 1)
cl <- makeCluster(num_cores)
registerDoParallel(cl)

clusterExport(cl, c("pMFTIW", "dMFTIW", "qMFTIW", 
                    "rg_rss_MFTIW", "rg_srs_MFTIW", 
                    "compute_stable_terms", "eval_single_obj", 
                    "fit_estimator", "EST_COLS",
                    "TRUE_ALPHA", "TRUE_THETA", "TRUE_B", "TRUE_PAR"))

simulation_results <- list()
start_time <- Sys.time()

for (config in SAMPLE_CONFIGS) {
  iter_start <- Sys.time()
  cat(paste0("[", format(iter_start, "%H:%M:%S"), "] Running Parallel Simulation for: ", config$label, " ... "))
  
  rep_results <- foreach(d = 1:D, .packages = c("stats")) %dopar% {
    if (config$scheme == "RSS") {
      sim_data <- rg_rss_MFTIW(config$k, config$c, TRUE_ALPHA, TRUE_THETA, TRUE_B)
    } else {
      sim_data <- rg_srs_MFTIW(config$n, TRUE_ALPHA, TRUE_THETA, TRUE_B)
    }
    
    est_matrix <- matrix(NA_real_, nrow = length(EST_COLS), ncol = 3)
    rownames(est_matrix) <- EST_COLS
    
    for (m_idx in seq_along(EST_COLS)) {
      est_matrix[m_idx, ] <- fit_estimator(EST_COLS[m_idx], sim_data, config$scheme, TRUE_PAR)
    }
    list(estimates = est_matrix, y_sorted = sim_data$y_sorted)
  }
  
  cat(paste0("Done (", round(difftime(Sys.time(), iter_start, units = "secs"), 1), "s)\n"))
  
  # Aggregate Parallel Worker Outputs
  metrics_results <- list()
  for (m_name in EST_COLS) {
    ests_mat <- do.call(rbind, lapply(rep_results, function(res) res$estimates[m_name, ]))
    valid_idx <- which(!is.na(ests_mat[, 1]) & !is.na(ests_mat[, 2]) & !is.na(ests_mat[, 3]))
    ests <- ests_mat[valid_idx, , drop = FALSE]
    
    if (nrow(ests) == 0) { 
      metrics_results[[m_name]] <- rep(NA, length(METRIC_LABELS))
      next 
    }
    
    bias_al <- mean(abs(ests[, 1] - TRUE_ALPHA))
    mse_al  <- mean((ests[, 1] - TRUE_ALPHA)^2)
    mre_al  <- mean(abs(ests[, 1] - TRUE_ALPHA) / TRUE_ALPHA)
    
    bias_th <- mean(abs(ests[, 2] - TRUE_THETA))
    mse_th  <- mean((ests[, 2] - TRUE_THETA)^2)
    mre_th  <- mean(abs(ests[, 2] - TRUE_THETA) / TRUE_THETA)
    
    bias_b  <- mean(abs(ests[, 3] - TRUE_B))
    mse_b   <- mean((ests[, 3] - TRUE_B)^2)
    mre_b   <- mean(abs(ests[, 3] - TRUE_B) / TRUE_B)
    
    d_abs_sum <- 0; d_max_sum <- 0
    for (k_i in seq_along(valid_idx)) {
      orig_d <- valid_idx[k_i]
      y_s <- rep_results[[orig_d]]$y_sorted
      F_true <- pMFTIW(y_s, TRUE_ALPHA, TRUE_THETA, TRUE_B)
      F_est  <- pMFTIW(y_s, ests[k_i, 1], ests[k_i, 2], ests[k_i, 3])
      diffs  <- abs(F_true - F_est)
      d_abs_sum <- d_abs_sum + sum(diffs) / config$n
      d_max_sum <- d_max_sum + max(diffs)
    }
    
    metrics_results[[m_name]] <- c(bias_al, mse_al, mre_al, 
                                   bias_th, mse_th, mre_th, 
                                   bias_b,  mse_b,  mre_b, 
                                   d_abs_sum / nrow(ests), d_max_sum / nrow(ests))
  }
  simulation_results[[config$label]] <- metrics_results
}

stopCluster(cl)
cat(paste0(">>> Simulation finished in ", round(difftime(Sys.time(), start_time, units = "mins"), 2), " minutes. <<<\n"))

# ------------------------------------------------------------------------------
# 6. EXPORT FINAL CSV TABLES & RANKS
# ------------------------------------------------------------------------------

final_table_list <- list()
ranks_summary_list <- list()

for (lbl in names(simulation_results)) {
  res_mat <- simplify2array(simulation_results[[lbl]])
  rownames(res_mat) <- METRIC_LABELS
  
  rank_mat <- t(apply(res_mat, 1, function(x) rank(x, na.last = "keep")))
  sum_ranks <- as.integer(colSums(rank_mat, na.rm = TRUE))
  rank_of_sums <- rank(sum_ranks, na.last = "keep")
  
  formatted_sum_ranks <- sapply(seq_along(sum_ranks), function(j) {
    paste0("$", sum_ranks[j], "^{\\left\\{", round(rank_of_sums[j], 0), "\\right\\}}$")
  })
  
  fmt_mat <- matrix(NA_character_, nrow(res_mat), ncol(res_mat))
  for (i in seq_len(nrow(res_mat))) {
    for (j in seq_len(ncol(res_mat))) {
      fmt_mat[i, j] <- paste0("$", round(res_mat[i, j], 4), "^{\\left\\{", round(rank_mat[i, j], 0), "\\right\\}}$")
    }
  }
  df_final <- as.data.frame(fmt_mat); colnames(df_final) <- EST_COLS
  df_final <- cbind(Configuration = lbl, Metric = METRIC_LABELS, df_final)
  sr_row_final <- setNames(c(lbl, "Sum of Ranks", formatted_sum_ranks), colnames(df_final))
  final_table_list[[lbl]] <- bind_rows(df_final, as.data.frame(t(sr_row_final)))
  
  formatted_entry <- paste0(sum_ranks, "^{", rank_of_sums, "}")
  rank_df <- as.data.frame(t(formatted_entry))
  colnames(rank_df) <- EST_COLS
  ranks_summary_list[[lbl]] <- cbind(Configuration = lbl, rank_df)
}

results_csv <- bind_rows(final_table_list)
write.csv(results_csv, "Final_MFTIW_RSS_3.csv", row.names = FALSE)

table_of_ranks <- bind_rows(ranks_summary_list)
write.csv(table_of_ranks, "Table_of_Rank_MFTIW_RSS_3.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 7. CONVERGENCE PLOTTING ENGINE (11 PLOTS COMPARING RSS vs. SRS)
# ------------------------------------------------------------------------------

clean_data <- results_csv %>%
  filter(Metric != "Sum of Ranks") %>%
  pivot_longer(cols = all_of(EST_COLS), names_to = "Estimator", values_to = "Raw_Value")

clean_data$Metric_Value_Numeric <- sapply(clean_data$Raw_Value, function(val_str) {
  as.numeric(sub("^\\$", "", sub("\\^.*", "", as.character(val_str))))
})

plot_df <- clean_data %>%
  mutate(
    Sampling_Scheme = if_else(grepl("RSS", Configuration), "RSS", "SRS"),
    n = sapply(Configuration, function(cfg) {
      if (grepl("RSS", cfg)) {
        k_val <- as.numeric(sub(".*k=([0-9]+).*", "\\1", cfg))
        c_val <- as.numeric(sub(".*c=([0-9]+).*", "\\1", cfg))
        return(k_val * c_val)
      } else {
        return(as.numeric(sub(".*n=([0-9]+).*", "\\1", cfg)))
      }
    })
  ) %>%
  separate(Metric, into = c("Metric_Type", "Parameter"), sep = "\\(", fill = "right") %>%
  mutate(
    Parameter = gsub("\\)", "", Parameter),
    Parameter = case_when(
      grepl("alpha", Parameter, ignore.case = TRUE) ~ "alpha",
      grepl("theta", Parameter, ignore.case = TRUE) ~ "theta",
      grepl("^b$",   Parameter, ignore.case = TRUE) ~ "b",
      TRUE ~ Parameter
    )
  )

plot_metric_1d <- function(df, metric_type, param_name, file_name) {
  df_filtered <- df %>% filter(Metric_Type == metric_type)
  if (!is.na(param_name)) df_filtered <- df_filtered %>% filter(Parameter == param_name)
  if (nrow(df_filtered) == 0) return(NULL)
  
  y_lab_expr <- if (is.na(param_name)) {
    switch(metric_type, "D_abs" = expression(D[abs]), "D_max" = expression(D[max]))
  } else if (param_name == "alpha") {
    switch(metric_type, "|Bias|" = expression(abs(Bias(alpha))), "MSE" = expression(MSE(alpha)), "MRE" = expression(MRE(alpha)))
  } else if (param_name == "theta") {
    switch(metric_type, "|Bias|" = expression(abs(Bias(theta))), "MSE" = expression(MSE(theta)), "MRE" = expression(MRE(theta)))
  } else if (param_name == "b") {
    switch(metric_type, "|Bias|" = expression(abs(Bias(b))), "MSE" = expression(MSE(b)), "MRE" = expression(MRE(b)))
  } else {
    expression(Value)
  }
  
  title_expr <- if (is.na(param_name)) {
    switch(metric_type, "D_abs" = expression(D[abs] ~ "Convergence (RSS vs. SRS)"), "D_max" = expression(D[max] ~ "Convergence (RSS vs. SRS)"))
  } else if (param_name == "alpha") {
    switch(metric_type, "|Bias|" = expression(abs(Bias(alpha)) ~ "for" ~ alpha), "MSE" = expression(MSE(alpha) ~ "for" ~ alpha), "MRE" = expression(MRE(alpha) ~ "for" ~ alpha))
  } else if (param_name == "theta") {
    switch(metric_type, "|Bias|" = expression(abs(Bias(theta)) ~ "for" ~ theta), "MSE" = expression(MSE(theta) ~ "for" ~ theta), "MRE" = expression(MRE(theta) ~ "for" ~ theta))
  } else if (param_name == "b") {
    switch(metric_type, "|Bias|" = expression(abs(Bias(b)) ~ "for" ~ b), "MSE" = expression(MSE(b) ~ "for" ~ b), "MRE" = expression(MRE(b) ~ "for" ~ b))
  }
  
  SAMPLE_SIZES <- c(15, 25, 50, 100)
  
  p <- ggplot(df_filtered, aes(x = n, y = Metric_Value_Numeric, 
                               color = Sampling_Scheme, group = Sampling_Scheme, shape = Sampling_Scheme)) +
    geom_line(linewidth = 0.85) + 
    geom_point(size = 2.4) +
    facet_wrap(~ Estimator, scales = "free_y", ncol = 5) +
    scale_x_continuous(breaks = SAMPLE_SIZES) +
    scale_color_manual(values = c("RSS" = "#b2182b", "SRS" = "#2166ac")) +
    scale_shape_manual(values = c("RSS" = 17, "SRS" = 16)) +
    labs(x = expression(n), y = y_lab_expr, title = title_expr) +
    theme_bw() + 
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
      legend.position = "bottom",
      legend.title = element_blank(),
      strip.text = element_text(face = "bold", size = 10),
      axis.text.x = element_text(angle = 35, hjust = 1, size = 8.5)
    )
  
  ggsave(file_name, plot = p, width = 12, height = 6.8, dpi = 300)
}

for (m_type in c("|Bias|", "MSE", "MRE")) {
  plot_metric_1d(plot_df, m_type, "alpha", paste0(gsub("\\|", "", m_type), "_alpha_MFTIW_RSS_3.png"))
  plot_metric_1d(plot_df, m_type, "theta", paste0(gsub("\\|", "", m_type), "_theta_MFTIW_RSS_3.png"))
  plot_metric_1d(plot_df, m_type, "b",     paste0(gsub("\\|", "", m_type), "_b_MFTIW_RSS_3.png"))
}

plot_metric_1d(plot_df, "D_abs", NA, "Abs_MFTIW_RSS_3.png")
plot_metric_1d(plot_df, "D_max", NA, "Max_MFTIW_RSS_3.png")

cat("\n*** COMPLETE: Unbiased Parallel MFTI-W simulation (D=500, RSS vs. SRS, 10 estimators) & 11 plot exports finished successfully. ***\n")