# Inspired by Kwon et al. (2008) https://www.stat.rice.edu/~marina/papers/proteomics08.pdf

library(mzrtsim)
rm(list = ls())


#### Settings ####
peak_sd           <- 0.25
baseline_ins      <- 0
signal_height     <- 500
noise_ins         <- 20
seed              <- 1004
n                 <- 2^18         
simulation_margin <- 3            
display_range     <- c(550, 630)  
profile_left      <- 2            
profile_right     <- 0.1          


#### Load data ####
data("monahrms1", package = "mzrtsim", envir = environment())
reference <- monahrms1[[1]]
cat("Reference:", reference$name, "\n")
ions      <- as.data.frame(reference$spectra[, c("mz", "ins")])
ions      <- ions[order(ions$mz), ]
ions$ins  <- ions$ins / max(ions$ins)
mz        <- seq(min(ions$mz) - simulation_margin, max(ions$mz) + simulation_margin, length.out = n)
mz_step   <- diff(range(mz)) / (n - 1)
signal    <- numeric(n)

for (j in seq_len(nrow(ions))) {
  signal <- signal + ions$ins[j] * exp(-0.5 * ((mz - ions$mz[j]) / peak_sd)^2)
}

signal    <- signal_height * signal / max(signal)
clean     <- baseline_ins + signal

#### Constant and decreasing noise SD ####

position    <- pmin(1, pmax(0, (mz - display_range[1]) / diff(display_range)))
relative_sd <- profile_left + (profile_right - profile_left) * position
profile_rms <- sqrt(mean(relative_sd^2))
sd_constant <- rep(noise_ins, n)
sd_variable <- noise_ins * relative_sd / profile_rms


set.seed(seed)
z                 <- rnorm(n, mean = 0, sd = 1)
noise_constant    <- sd_constant * z
noise_variable    <- sd_variable * z
observed_constant <- clean + noise_constant
observed_variable <- clean + noise_variable
noise_comparison  <- list(constant = list(clean = clean, observed = observed_constant, sd = sd_constant),
                          variable = list(clean = clean, observed = observed_variable, sd = sd_variable))




#### Export spectra ####
in_view  <- mz >= display_range[1] & mz <= display_range[2]
y_limits <- range(clean[in_view], observed_constant[in_view], observed_variable[in_view])
pdf_stem <- paste0("variable_noise_comparison_", paste(display_range, collapse = "_"))
pdf_file <- file.path(paste0(pdf_stem, ".pdf"))
panel_titles <- c(paste("Even noise: constant SD =", noise_ins),
                  sprintf("Uneven noise: SD decreases from %.1f to %.1f across m/z %g-%g",
                          noise_ins * profile_left / profile_rms,
                          noise_ins * profile_right / profile_rms,
                          display_range[1], display_range[2]))
pdf(pdf_file, width = 12, height = 9)
tryCatch({
  par(mfrow = c(2, 1), mar = c(4, 4, 3, 1), oma = c(0, 0, 2, 0))
  for (k in seq_along(noise_comparison)) {
    result <- noise_comparison[[k]]
    plot(mz[in_view], result$observed[in_view], type = "l", col = "gray65",
         xlab = "m/z", ylab = "Intensity", main = panel_titles[k],
         xlim = display_range, ylim = y_limits, xaxs = "i")
    lines(mz[in_view], clean[in_view], col = "blue", lwd = 1.5)
    legend("topright", c("Noisy observations", "Same clean reference"),
           col = c("gray65", "blue"), lty = 1, lwd = c(1, 1.5), bty = "n", cex = 0.85)
  }
}, finally = dev.off())



