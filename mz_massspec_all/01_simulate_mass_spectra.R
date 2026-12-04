# Simulate and plot the first compound in the monahrms1 library.
# Inspired by Kwon et al. (2008) https://www.stat.rice.edu/~marina/papers/proteomics08.pdf
# Inspired by Spainhour et al. (2019) https://pmc.ncbi.nlm.nih.gov/articles/PMC6764515/
# Applied first-order autoregressive regression (AR1): u_i = rho * u_{i-1} + sqrt(1 - rho^2) * z_i

library(mzrtsim)
library(stats)
rm(list = ls())
#### Simulation settings ####
n                   <- 2^18
window_width_mz     <- 100
peak_sd             <- 0.25
signal_height       <- 250
baseline_left       <- 75
baseline_right      <- 25
overall_noise_sd    <- 12.5
correlation_length  <- 0.3
noise_left          <- 0.8
noise_right         <- 0.1

#### Load the compound ####
data("monahrms1", package = "mzrtsim", envir = environment())
compound <- monahrms1[[1]]
ions     <- as.data.frame(compound$spectra[, c("mz", "ins"), drop = F])
ions     <- ions[is.finite(ions$mz) & ions$mz > 0 & is.finite(ions$ins) & ions$ins >= 0, ]
ions     <- ions[order(ions$mz), ]
ions$ins <- ions$ins / max(ions$ins)

#### Build the m/z grid and Gaussian peaks ####
main_peak_mz <- ions$mz[which.max(ions$ins)]
center_step  <- min(10, window_width_mz)
center_mz    <- center_step * round(main_peak_mz / center_step)
window_start <- max(0, center_mz - window_width_mz / 2)
mz_window    <- window_start + c(0, window_width_mz)

mz_limits <- range(ions$mz, mz_window)
mz        <- seq(mz_limits[1], mz_limits[2], length.out = n)
mz_step   <- diff(mz_limits) / (n - 1)

signal <- numeric(n)
left   <- findInterval(ions$mz - 4 * peak_sd, mz) + 1
right  <- findInterval(ions$mz + 4 * peak_sd, mz)
for (j in seq_len(nrow(ions))) {
  points <- seq.int(left[j], right[j])
  signal[points] <- signal[points] + ions$ins[j] * exp(-0.5 * ((mz[points] - ions$mz[j]) / peak_sd)^2)
}

#### Add the baseline and correlated noise ####
position        <- pmin(1, pmax(0, (mz - mz_window[1]) / window_width_mz))
baseline_weight <- expm1(3 * (1 - position)) / expm1(3)
baseline        <- baseline_right + (baseline_left - baseline_right) * baseline_weight
clean           <- baseline + signal_height * signal / max(signal)
relative_sd     <- noise_left + (noise_right - noise_left) * position
local_sd        <- overall_noise_sd * relative_sd / sqrt(mean(relative_sd^2))
rho             <- exp(-mz_step / correlation_length)

set.seed(1004)
z               <- rnorm(n)
innovations     <- sqrt(1 - rho^2) * z
innovations[1] <- z[1]
ar_noise        <- as.numeric(filter(innovations, rho, method = "recursive"))
noisy           <- pmax(clean + local_sd * ar_noise, 0)

#### Normalize spectrum on the same scale ####
intensity_scale <- max(clean, noisy)

spectrum <- list(name = compound$name, mz = mz, mz_step = mz_step,
                 mz_window = mz_window, reference_ion_count = nrow(ions),
                 intensity_scale = intensity_scale, clean = clean / intensity_scale,
                 noisy = noisy / intensity_scale, baseline = baseline / intensity_scale)

#### Export the clean and noisy spectra ####
in_window <- mz >= mz_window[1] & mz <= mz_window[2]
pdf("01_first_compound_spectrum.pdf", width = 10, height = 5.4, title = spectrum$name)
par(mar = c(4.6, 5.0, 3.6, 1.4), las = 1)
plot(mz[in_window], spectrum$noisy[in_window], type = "l", lwd = 0.65,
     col = "grey55", xlab = "m/z", ylab = "Normalized intensity",
     xlim = mz_window, ylim = c(0, 1), main = spectrum$name)
lines(mz[in_window], spectrum$clean[in_window], col = "#275DAB", lwd = 1.5)
legend("topright", c("Noisy", "Clean"), col = c("grey55", "#275DAB"), lty = 1, lwd = c(0.65, 1.5), bty = "n")
dev.off()
