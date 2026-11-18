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
## 2. peak-height error
## 3. peak-location error
## 4. artificial bumps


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

# decompose the noisy signal at multiple levels using Daubechies-4
wav <- wd(noisy,
          filter.number = 4, # smoothness ?
          family = "DaubExPhase") # Daubechies
plot(wav)

# estimate noise from the finest-scale detail coefficients
J <- nlevelsWT(wav) # 10 levels, starting from 0
D <- accessD(wav, level = J - 1)  # finest-scale detail coefficients
sigma_hat <- median(abs(D)) / 0.6745


#### Universal threshold method ####
lambda_univ <- median(abs(D)) * sqrt(2 * log(length(noisy))) / 0.6745 # universal threshold

for (method in c("soft", "hard")) {
  w_shrunk <- threshold(wav,
                        levels = 0:(J - 1),
                        policy = "manual",
                        value = lambda_univ,
                        type = method)
  
  denoised <- wr(w_shrunk) # reconstruct the denoised signal
  
  plot_denoising(denoised, method)
  
  save_denoising_pdf(denoised, paste("Universal", method), paste0("wavelet_denoising_universal", method, ".pdf"))
  
  cat("\n", method, "thresholding\n")
  print(c(noisy_RMSE = sqrt(mean((noisy - clean)^2)),
          denoised_RMSE = sqrt(mean((denoised - clean)^2))))
}

# soft thresholding
# noisy_RMSE denoised_RMSE 
# 0.19783619    0.08898071 
# 
# hard thresholding
# noisy_RMSE denoised_RMSE 
# 0.19783619    0.03028304 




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


print(c(noisy_RMSE = sqrt(mean((noisy - clean)^2)),
        sure_RMSE = sqrt(mean((denoised_sure - clean)^2))))
# noisy_RMSE  sure_RMSE 
# 0.1978362  0.1495677 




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

print(c(noisy_RMSE = sqrt(mean((noisy - clean)^2)),
        heursure_RMSE = sqrt(mean((denoised_heursure - clean)^2))))
# noisy_RMSE heursure_RMSE 
# 0.19783619    0.03517299 


