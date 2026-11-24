# Correlated noise occurs when measurements at nearby m/z values fluctuate together.
# Instrument processing can introduce this pattern, and a series of upward
# fluctuations can resemble a weak peak. I'm adding correlated noise to make
# the simulated spectra more representative of real mass spectra.

# Inspired by Spainhour et al. (2019) https://pmc.ncbi.nlm.nih.gov/articles/PMC6764515/
# Applied first-order autoregressive regression (AR1): u_i = rho * u_{i-1} + sqrt(1 - rho^2) * z_i


library(mzrtsim)
rm(list = ls())

#### Settings ####
peak_sd           <- 0.25
baseline_ins      <- 0
signal_height     <- 500
noise_ins         <- 20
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
noise_sd           <- noise_ins * relative_sd / profile_rms

set.seed(seed)
norm <- rnorm(n) # N(0,1)
z_independent <- norm
z_correlated <- numeric(n)
z_correlated[1] <- norm[1]  # N(0,1) stationary initialization
for (i in 2:n) {
  z_correlated[i] <- rho * z_correlated[i - 1] + sqrt(1 - rho^2) * norm[i]
}
# Var(z[i]) = rho^2 * 1 + (1-rho^2) * 1 = 1 at every point.
noise_independent <- noise_sd * z_independent
noise_correlated <- noise_sd * z_correlated
observed_independent <- clean + noise_independent
observed_correlated <- clean + noise_correlated
correlated_spectra <- list(independent = list(clean = clean, observed = observed_independent, sd = noise_sd),
                           correlated = list(clean = clean, observed = observed_correlated, sd = noise_sd))

#### Export spectra ####
# a narrow view resolves fluctuations hidden by dense plotting over 80 m/z.
zoom_range <- c(display_range[1], display_range[1] + diff(display_range) / 20)
view_ranges <- list(display_range, zoom_range)
view_masks <- lapply(view_ranges, function(r) mz >= r[1] & mz <= r[2])
stopifnot(all(vapply(view_masks, sum, numeric(1)) >= 2))
view_ylims <- lapply(view_masks, function(v) {
  range(clean[v], observed_independent[v], observed_correlated[v])
})
view_names <- c("Full view", "Detail")
noise_names <- c("Independent Gaussian", sprintf("AR(1): rho = %.4f", rho))
pdf_file <- file.path(paste0("correlated_noise_comparison_", paste(display_range, collapse = "_"), ".pdf"))

pdf(pdf_file, width = 12, height = 9)
tryCatch({
  par(mfrow = c(2, 2), mar = c(4, 4, 3, 1), oma = c(2, 0, 4, 0))
  for (k in seq_along(correlated_spectra)) {
    for (j in seq_along(view_ranges)) {
      v <- view_masks[[j]]
      plot(mz[v], correlated_spectra[[k]]$observed[v], type = "l",
           col = "gray60", xlab = "m/z", ylab = "Intensity",
           main = paste(noise_names[k], "|", view_names[j]), cex.main = 1,
           xlim = view_ranges[[j]], ylim = view_ylims[[j]], xaxs = "i")
      lines(mz[v], clean[v], col = "blue", lwd = 1.5)
      legend("topright", c("Noisy spectrum", "Same clean reference"),
             col = c("gray60", "blue"), lty = 1, lwd = c(1, 1.5),
             bty = "n", cex = 0.8)
    }
  }
}, finally = dev.off())


