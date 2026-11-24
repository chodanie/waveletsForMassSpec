# Compare AR(1) noise levels on the same reference mass spectrum.

library(mzrtsim)

#### Settings ####
peak_sd           <- 0.25
baseline_ins      <- 0
signal_height     <- 500
noise_levels      <- seq(5, 60, by = 5)  # Overall noise SD in intensity units
seed              <- 1004
n                 <- 2^18
display_range     <- c(550, 630)
noise_left        <- 2
noise_right       <- 0.1


#### Load data ####
data("monahrms1", package = "mzrtsim", envir = environment())
reference <- monahrms1[[1]]
ions      <- as.data.frame(reference$spectra[, c("mz", "ins")])
ions      <- ions[order(ions$mz), ]
ions$ins  <- ions$ins / max(ions$ins)
mz        <- seq(min(ions$mz), max(ions$mz), length.out = n)
mz_step   <- diff(range(mz)) / (n - 1)
signal    <- numeric(n)

for (j in seq_len(nrow(ions))) {
  signal <- signal + ions$ins[j] * exp(-0.5 * ((mz - ions$mz[j]) / peak_sd)^2)
}

signal    <- signal_height * signal / max(signal)
clean     <- baseline_ins + signal

#### Noise settings ####
correlation_length <- 0.05  # decides how much influence carries over from the previous point
rho                <- exp(-mz_step / correlation_length)
position           <- pmin(1, pmax(0, (mz - display_range[1]) / diff(display_range)))
relative_sd        <- noise_left + (noise_right - noise_left) * position
profile_rms        <- sqrt(mean(relative_sd^2))

set.seed(seed)
norm <- rnorm(n) # N(0,1)
z_correlated <- numeric(n)
z_correlated[1] <- norm[1]  # N(0,1) stationary initialization
for (i in 2:n) {
  z_correlated[i] <- rho * z_correlated[i - 1] + sqrt(1 - rho^2) * norm[i]
}
# Var(z[i]) = rho^2 * 1 + (1-rho^2) * 1 = 1 at every point.

#### Simulate each noise level ####
# Reuse one AR(1) noise sequence at every level and scale its amplitude.
spectra_by_noise_level <- lapply(noise_levels, function(overall_sd) {
  noise_sd <- overall_sd * relative_sd / profile_rms
  list(
    overall_sd = overall_sd,
    noise_sd = noise_sd,
    correlated = clean + noise_sd * z_correlated
  )
})

#### Export spectra ####
in_view <- mz >= display_range[1] & mz <= display_range[2]
stopifnot(sum(in_view) >= 2)

y_limits <- range(clean[in_view])
for (level in spectra_by_noise_level) {
  y_limits <- range(y_limits, level$correlated[in_view])
}

pdf_file <- paste0("noise_level_comparison_", paste(display_range, collapse = "_"), ".pdf")
pdf(pdf_file, width = 16, height = 13)
tryCatch({
  par(mfrow = c(ceiling(length(noise_levels) / 3), 3),
      mar = c(3.8, 4, 2.5, 1), oma = c(0, 0, 4, 0), cex = 1)
  for (level in spectra_by_noise_level) {
    plot(mz[in_view], level$correlated[in_view], type = "l",
         col = "gray60", xlab = "m/z", ylab = "Intensity",
         main = sprintf("Overall noise SD %g", level$overall_sd),
         xlim = display_range, ylim = y_limits, xaxs = "i")
    lines(mz[in_view], clean[in_view], col = "blue", lwd = 1.5)
  }
  mtext(sprintf("AR(1) noise comparison | m/z %g to %g", display_range[1], display_range[2]),
        outer = TRUE, line = 2.2, font = 2, cex = 1.2)
  mtext("Gray line = noisy spectrum  |  Blue line = clean reference",
        outer = TRUE, line = 0.65, cex = 0.9)
}, finally = dev.off())
