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
## 2. SureShrink (rigrsure) threshold 
## 3. Heursure threshold
## 4. The minimax method

# Thresholding operations: soft and hard thresholding. Both set coefficients with magnitudes less than the threshold
# to 0; they only differ in how to deal with coefficients above the threshold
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



# install.packages("wavethresh", repos = "https://cloud.r-project.org")
library(wavethresh)

# decompose the noisy signal to multilevels using Daubechies-4
wav <- wd(noisy,
          filter.number = 4, # smoothness ?
          family = "DaubExPhase") # Daubechies
plot(wav)

# estimate noise from the finest-scale detail coefficients
J <- nlevelsWT(wav) # 10 levels, strating from 0
D <- accessD(wav, level = J - 1)  # finest-scale detail coefficients
lambda <- median(abs(D)) * sqrt(2 * log(length(noisy))) / 0.6745 # universal threshold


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


for (method in c("soft", "hard")) {
  w_shrunk <- threshold(w,
                        levels = 0:(J - 1),
                        policy = "manual",
                        value = lambda,
                        type = method)
  
  # reconstruct the denoised signal
  denoised <- wr(w_shrunk)
  plot_denoising(denoised, method)
  
  
  pdf(paste0("wavelet_denoising_", method, ".pdf"),
      width = 10, height = 6)
  plot_denoising(denoised, method)
  dev.off()
  
  # Compare errors against the known clean signal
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



