setwd("C:\\Users\\Dr. O. J. Obulezi\\Documents\\R projects\\MFTIHT-W")

# ==============================================================================
# 1. Define the CDF, PDF, and Hazard Rate Function of the MFTI-W Distribution
# Support: x > 0; Parameters: alpha > 0, theta > 0, b > 0
# ==============================================================================

# CDF: G(x; alpha, theta, b) = [exp(theta * x^alpha) - 1]^(1/b) / (1 + [exp(theta * x^alpha) - 1]^(1/b))
cdf_mftiw <- function(x, alpha, theta, b) {
  z <- theta * (x^alpha)
  E <- expm1(z)
  W <- E^(1 / b)
  return(W / (1 + W))
}

# PDF: g(x; alpha, theta, b) = ((alpha * theta / b) * x^(alpha-1) * exp(theta * x^alpha) * [exp(theta * x^alpha) - 1]^(1/b - 1)) / {1 + [exp(theta * x^alpha) - 1]^(1/b)}^2
pdf_mftiw <- function(x, alpha, theta, b) {
  z <- theta * (x^alpha)
  E <- expm1(z)
  W <- E^(1 / b)
  num <- (alpha * theta / b) * (x^(alpha - 1)) * exp(z) * (E^((1 / b) - 1))
  den <- (1 + W)^2
  return(num / den)
}

# Hazard Function: h(x) = g(x) / [1 - G(x)]
hrf_mftiw <- function(x, alpha, theta, b) {
  g <- pdf_mftiw(x, alpha, theta, b)
  G <- cdf_mftiw(x, alpha, theta, b)
  return(g / (1 - G))
}

# ==============================================================================
# 2. Define 6 parameter combinations (alpha, theta, b) showcasing shape flexibility
# Note: Near x -> 0+, g(x) ~ x^(alpha/b - 1):
#   - alpha / b < 1  => decreasing PDF & decreasing/bathtub HRF
#   - alpha / b == 1 => finite positive density at 0
#   - alpha / b > 1  => unimodal PDF & increasing/upside-down bathtub HRF
# ==============================================================================

params <- list(
  c(alpha = 0.6, theta = 0.8, b = 1.2),  # Decreasing PDF (alpha/b = 0.5 < 1) & Decreasing HRF
  c(alpha = 0.7, theta = 0.5, b = 1.5),  # Reverse-J PDF & Bathtub-like HRF
  c(alpha = 1.0, theta = 1.0, b = 1.0),  # Exponential-type PDF (alpha/b = 1) & Increasing HRF
  c(alpha = 1.5, theta = 0.8, b = 1.2),  # Right-skewed unimodal PDF & Increasing HRF
  c(alpha = 2.0, theta = 0.5, b = 1.5),  # Symmetric-like unimodal PDF & Steeply increasing HRF
  c(alpha = 2.5, theta = 0.4, b = 0.8)   # Sharp unimodal PDF & Rapidly increasing HRF
)

# Visual styling for the 6 curves
colors <- c("black", "red", "blue", "darkgreen", "purple", "darkorange")
ltys   <- c(1, 2, 3, 4, 5, 6)

# Create clean legend labels using plotmath list() grouping
legend_labels <- sapply(params, function(p) {
  as.expression(bquote(list(alpha == .(p["alpha"]), theta == .(p["theta"]), b == .(p["b"]))))
})

# ==============================================================================
# PLOT 1: Probability Density Function (PDF)
# ==============================================================================
x_pdf <- seq(0.01, 4, length.out = 1000)

# Compute PDF values for all 6 parameter sets
pdf_vals <- sapply(params, function(p) {
  pdf_mftiw(x_pdf, p["alpha"], p["theta"], p["b"])
})

# Open a new Windows graphics device
windows(width = 8, height = 6)
par(mar = c(4.5, 4.5, 3, 1.5))

# Plot the first curve
plot(x_pdf, pdf_vals[, 1], type = "l", col = colors[1], lty = ltys[1], lwd = 5,
     ylim = c(0, 1.5),
     xlab = expression(x), ylab = expression(g(x)),
     main = "",
     cex.lab = 1.2, cex.main = 1.3, las = 1)

# Add the remaining 5 curves
for (i in 2:6) {
  lines(x_pdf, pdf_vals[, i], col = colors[i], lty = ltys[i], lwd = 5)
}

# Add legend
legend("topright", legend = legend_labels, col = colors, lty = ltys, lwd = 5,
       bty = "n", cex = 0.95)


# ==============================================================================
# PLOT 2: Hazard Rate Function (HRF)
# ==============================================================================
x_hrf <- seq(0.01, 4, length.out = 1000)

# Compute Hazard values for all 6 parameter sets
hrf_vals <- sapply(params, function(p) {
  hrf_mftiw(x_hrf, p["alpha"], p["theta"], p["b"])
})

# Open a second Windows graphics device
windows(width = 8, height = 6)
par(mar = c(4.5, 4.5, 3, 1.5))

# Cap y-axis max so decreasing hazard spikes near x = 0 don't flatten other curves
ylim_max <- min(max(hrf_vals, na.rm = TRUE), 3.0)

plot(x_hrf, hrf_vals[, 1], type = "l", col = colors[1], lty = ltys[1], lwd = 5,
     ylim = c(0, ylim_max),
     xlab = expression(x), ylab = expression(h(x)),
     main = "",
     cex.lab = 1.2, cex.main = 1.3, las = 1)

# Add the remaining 5 curves
for (i in 2:6) {
  lines(x_hrf, hrf_vals[, i], col = colors[i], lty = ltys[i], lwd = 5)
}

# Add legend
legend("topright", legend = legend_labels, col = colors, lty = ltys, lwd = 5,
       bty = "n", cex = 0.95)