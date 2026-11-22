# exploratory simulation

# Discrete wavelet transform: denoising and compression of signals and images
# Steps of wavelet denoising:
## 1. perform a multilevel wavelet decomposition
## 2. identify a thresholding technique
## 3. threshold the detail coefficients and reconstruct the signals

# Potential wavelet types:
## 1. Haar: simplest orthogonal wavelet, roughest
## 2. Daubechies: orthogonal, smoother than Haar, rounded peaks 
## 3. Symlet: orthogonal, nearly symmetric, similar to Daubechies
## 4. Biorthogonal: not orthogonal, symmetric? not sure

# Potential threshold-selection rules:
## 1. The universal threshold: sqrt(2 * log(length(x))) * median(abs(D)) / 0.6745; x := signal; D := set of first-level detail coefficients
##    - estimated noise standard deviation: median(abs(D)) / 0.6745, assume noise ~ N(0, σ), median |ε|= 0.6745 σ; ε := noise value; σ := SD
##    - sqrt(2 * log(length(x))) raises the cutoff b/c with lots of coefficients, some pure noise values will still be unusually big by chance
## 2. SureShrink (rigrsure) threshold (SURE := Stein’s Unbiased Risk Estimate)
##    - under the Gaussian noise model, it estimates expected squared reconstruction error without requiring the clean signal.
##    - SureShrink selects thresholds for soft thresholding
## 3. Heursure threshold
##    - checks a group of coefficients by comparing their observed energy with the energy expected from noise alone, then decide 
##      which of above methods to use. energy is the sum of squared coefficient values. 
## 4. The minimax method (removed: too hard to calculate..)
##    - choose a threshold minimising the largest expected error across a specified class of possible clean signals.

# Thresholding operations: soft and hard thresholding. Both set coefficients with magnitudes less than the threshold
# to 0; they only differ in how they deal with coefficients above the threshold
## soft thresholding: coefficients shrink to 0 by subtracting the threshold value from the coefficient value
## hard thresholding: stay as is

# Potential methods of evaluating goodness of fit:
## 1. RMSE 
## 2. peak-height error: does the peak retain its intensity?
##    - absolute peak-height error = abs(denoised estimated peak height - true height) (for each peak)
##    - mean peak-height error = mean(absolute peak-height errors) (in general)
## 3. peak-location error: does the peak stay in the correct position?
##    - absolute peak-location error = recovered peak position - true peak position (for each peak)
##    - mean peak-location error = mean(absolute peak-location errors) (in general)
## 4. artificial bumps: does denoising create peaks that do not exist?
##    - false peak fraction = N_false / N_detected 
##    - use findpeaks() in `matter`package: https://bioc-release.r-universe.dev/matter/doc/manual.html#findpeaks
##    - ... hard to find universal parameters to identify peaks, use it as supplemental information?





rm(list = ls())
set.seed(1004)

x <- seq(0, 1, length.out = 1024)
clean <- exp(-0.5 * ((x - 0.3) / 0.03)^2) + 0.5 * exp(-0.5 * ((x - 0.7) / 0.05)^2)
noisy <- clean + rnorm(length(x), mean = 0, sd = 0.2)

plot(x, noisy, type = "l", col = "gray60",
     xlab = "X", ylab = "Y")
lines(x, clean, col = "#2d6cdf", lwd = 3)

legend("topleft",
       legend = c("Noisy signal", "Clean signal"),
       col = c("gray60", "#2d6cdf"),
       lty = 1,
       lwd = c(1, 2),
       bty = "n")

plot_denoising <- function(denoised, method) {
  plot(x, noisy, type = "l", col = "gray60",
       ylim = range(noisy, clean, denoised),
       xlab = "X", ylab = "Y",
       main = paste("Wavelet denoising (", method, ")", sep = ""))
  lines(x, clean, col = "#2d6cdf", lwd = 3)
  lines(x, denoised, col = "#8c2230", lwd = 3, lty = 2)
  legend("topright",
         legend = c("Noisy", "Clean", "Denoised"),
         col = c("gray60", "#2d6cdf", "#8c2230"),
         lty = c(1, 1, 2), lwd = c(1, 2, 2), bty = "n")
}


save_denoising_pdf <- function(denoised, method, filename) {
  pdf(filename, width = 10, height = 6)
  on.exit(dev.off())
  plot_denoising(denoised, method)
}

# install.packages("wavethresh", repos = "https://cloud.r-project.org")

library(wavethresh)
library(matter)

# decompose the noisy signal at multiple levels using Daubechies-4
wav <- wd(noisy,
          filter.number = 4, # smoothness ?
          family        = "DaubExPhase") # Daubechies
plot(wav) # check

# estimate noise from the finest-scale detail coefficients
J <- nlevelsWT(wav) # 10 levels, starting from 0
D <- accessD(wav, level = J - 1)  # finest-scale detail coefficients
sigma_hat <- median(abs(D)) / 0.6745


#### Universal threshold method ####
lambda_univ <- median(abs(D)) * sqrt(2 * log(length(noisy))) / 0.6745 # universal threshold

peak_positions <- c(0.3, 0.7)
peak_windows <- lapply(peak_positions, function(p) {which(abs(x - p) <= 0.05)})
true_heights <- sapply(peak_windows, function(idx) {max(clean[idx])})

for (method in c("soft", "hard")) {
  w_shrunk <- threshold(wav,
                        levels = 0:(J - 1),
                        policy = "manual",
                        value  = lambda_univ,
                        type   = method)
  
  denoised <- wr(w_shrunk)
  
  plot_denoising(denoised, method)
  
  save_denoising_pdf(denoised,
                     paste("Universal", method),
                     paste0("wavelet_denoising_universal", method, ".pdf"))
  
  cat("\n", method, "thresholding\n")
  
  # RMSE
  print(c(noisy_RMSE    = sqrt(mean((noisy - clean)^2)),
          denoised_RMSE = sqrt(mean((denoised - clean)^2))))
  
  # the highest point within each peak window
  estimated_indices   <- sapply(peak_windows, function(idx) {idx[which.max(denoised[idx])] })
  estimated_heights   <- denoised[estimated_indices]
  estimated_positions <- x[estimated_indices]
  
  # absolute errors for each peak
  height_errors   <- abs(estimated_heights - true_heights)
  location_errors <- abs(estimated_positions - peak_positions)
  
  # artificial bumps
  location_tol   <- 0.05 # matching tolerance in x-axis units
  min_prominence <- 0.05 # illustrative cutoff in intensity units
  detected <- as.integer(findpeaks(denoised,
                                   width = 3L,
                                   prominence = min_prominence,
                                   relheight = 0))
  found <- !is.na(estimated_indices)
  n_detected     <- length(detected); n_detected
  n_matched      <- sum(found); n_matched
  n_false        <- n_detected - n_matched; n_false
  false_fraction <- ifelse(n_detected > 0, n_false / n_detected, NA_real_); false_fraction

  
  print(data.frame(true_position           = peak_positions,
                   estimated_position      = estimated_positions,
                   true_height             = true_heights,
                   estimated_height        = estimated_heights,
                   absolute_height_error   = height_errors,
                   absolute_location_error = location_errors,
                   n_detected_peak         = n_detected,
                   n_artificial_peak       = n_false))
  
  
  # mean errors for each peak
  print(c(mean_peak_height_error = mean(height_errors),
          mean_peak_location_error = mean(location_errors),
          artificial_bumps_frac =  false_fraction))
}

# soft thresholding
# noisy_RMSE denoised_RMSE 
# 0.19783619    0.08898071 
# true_position estimated_position true_height estimated_height absolute_height_error absolute_location_error
# 1           0.3          0.2932551   0.9999947        0.6950501             0.3049446             0.006744868
# 2           0.7          0.6930596   0.4999990        0.3330119             0.1669872             0.006940371
# n_detected_peak n_artificial_peak
# 1               2                 0
# 2               2                 0
# mean_peak_height_error mean_peak_location_error    artificial_bumps_frac 
# 0.23596586               0.00684262               0.00000000 
# 
# hard thresholding
# noisy_RMSE denoised_RMSE 
# 0.19783619    0.03028304 
# true_position estimated_position true_height estimated_height absolute_height_error absolute_location_error
# 1           0.3          0.2932551   0.9999947        1.0108601            0.01086539            6.744868e-03
# 2           0.7          0.6999022   0.4999990        0.5212925            0.02129342            9.775171e-05
# n_detected_peak n_artificial_peak
# 1               3                 1
# 2               3                 1
# mean_peak_height_error mean_peak_location_error    artificial_bumps_frac 
# 0.01607940               0.00342131               0.33333333 




#### SureShrink (soft thresholding) ####
# calculate each level separately
lambda_sure <- sapply(0:(J - 1), function(j) {
  threshold(wav,
            levels = j, # level j
            policy = "sure",
            type = "soft",
            by.level = FALSE, # already receives just one level
            dev = function(z) sigma_hat^2, # every level uses the same estimated variance
            force.sure = TRUE, # always use the SURE threshold, with no built-in universal fallback
            return.threshold = TRUE)
})
print(data.frame(level = 0:(J - 1), cutoff = lambda_sure))

wav_sure <- threshold(wav,
                      levels = 0:(J - 1),
                      policy = "manual",
                      value = lambda_sure,
                      type = "soft")

denoised_sure <- wr(wav_sure)

plot_denoising(denoised_sure, "SureShrink (soft)")

save_denoising_pdf(denoised_sure, "SureShrink (soft)", "wavelet_denoising_sureshrink_soft.pdf")

estimated_indices   <- sapply(peak_windows, function(idx) {idx[which.max(denoised_sure[idx])]})
estimated_heights   <- denoised_sure[estimated_indices]
estimated_positions <- x[estimated_indices]
height_errors       <- abs(estimated_heights - true_heights)
location_errors     <- abs(estimated_positions - peak_positions)

location_tol   <- 0.05
min_prominence <- 0.05
detected <- as.integer(findpeaks(denoised_sure,
                                 width = 3L,
                                 prominence = min_prominence,
                                 relheight = 0))
found <- vapply(peak_positions, function(p) {any(abs(x[detected] - p) <= location_tol)}, logical(1))
n_detected <- length(detected); n_detected
n_matched  <- sum(found); n_matched
n_false    <- n_detected - n_matched; n_false
false_fraction <- ifelse(n_detected > 0, n_false / n_detected, NA_real_); false_fraction


print(c(noisy_RMSE = sqrt(mean((noisy - clean)^2)),
        sure_RMSE = sqrt(mean((denoised_sure - clean)^2)),
        mean_peak_height_error = mean(height_errors),
        mean_peak_location_error = mean(location_errors),
        detected_peaks = n_detected,
        artificial_bumps = n_false,
        artificial_bumps_frac = false_fraction,
        missed_peaks = sum(!found)))
# noisy_RMSE                sure_RMSE   mean_peak_height_error mean_peak_location_error           detected_peaks         artificial_bumps    artificial_bumps_frac 
# 0.19783619               0.14956766               0.23014671               0.00684262              38.00000000              36.00000000               0.94736842 




#### Heursure (soft thresholding) ####
# with energy check
lambda_heursure <- sapply(0:(J - 1), function(j) {
  d <- accessD(wav, level = j)
  m <- length(d)
  z <- d / sigma_hat
  universal_j <- sigma_hat * sqrt(2 * log(m)) # level specific
  
  excess_energy <- (sum(z^2) - m) / m # energy observed - energy expected from noise alone
  boundary <- log2(m)^(3 / 2) / sqrt(m) # fixed boundary calc
  
  if (excess_energy < boundary) {
    return(universal_j)
  }
  
  sure_j <- threshold(wav,
                      levels = j,
                      policy = "sure",
                      type = "soft",
                      by.level = FALSE,
                      dev = function(z) sigma_hat^2,
                      force.sure = TRUE,
                      return.threshold = TRUE)
  min(sure_j, universal_j)
})

print(data.frame(level = 0:(J - 1), cutoff = lambda_heursure))

wav_heursure <- threshold(wav,
                          levels = 0:(J - 1),
                          policy = "manual",
                          value = lambda_heursure,
                          type = "soft")

denoised_heursure <- wr(wav_heursure)

plot_denoising(denoised_heursure, "Heursure (soft)")

save_denoising_pdf(denoised_heursure, "Heursure (soft)", "wavelet_denoising_heursure_soft.pdf")


estimated_indices <- sapply(peak_windows, function(idx) {idx[which.max(denoised_heursure[idx])]})
estimated_heights <- denoised_heursure[estimated_indices]
estimated_positions <- x[estimated_indices]
height_errors <- abs(estimated_heights - true_heights)
location_errors <- abs(estimated_positions - peak_positions)

location_tol <- 0.05
min_prominence <- 0.04
detected <- as.integer(findpeaks(denoised_heursure,
                                 width = 3L,
                                 prominence = min_prominence,
                                 relheight = 0))
found <- vapply(peak_positions, function(p) {any(abs(x[detected] - p) <= location_tol)}, logical(1))
n_detected <- length(detected)
n_matched <- sum(found)
n_false <- n_detected - n_matched
false_fraction <- ifelse(n_detected > 0, n_false / n_detected, NA_real_); false_fraction


print(c(noisy_RMSE = sqrt(mean((noisy - clean)^2)),
        heursure_RMSE = sqrt(mean((denoised_heursure - clean)^2)),
        mean_peak_height_error = mean(height_errors),
        mean_peak_location_error = mean(location_errors),
        detected_peaks = n_detected,
        artificial_bumps = n_false,
        artificial_bumps_frac = false_fraction,
        missed_peaks = sum(!found)))
# noisy_RMSE            heursure_RMSE   mean_peak_height_error mean_peak_location_error           detected_peaks 
# 0.197836193              0.035172991              0.054666683              0.005767351              3.000000000 
# artificial_bumps    artificial_bumps_frac             missed_peaks 
# 1.000000000              0.333333333              0.000000000 


