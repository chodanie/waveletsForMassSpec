library(mzrtsim)
rm(list = ls())

#### Settings ####
sd_values     <- c(0.05, 0.10, 0.25, 0.50)  # Peak width in m/z units
baseline_ins  <- 0                          # baseline intensity
noise_ins     <- 50                         # fixed intensity
signal_height <- 500                        # height of the largest peak
seed          <- 1004
n             <- 2^18                       # grid for later wavelet input
display_range <- c(550, 630)                # plot display range

#### Data ####
data("monahrms1", package = "mzrtsim")
reference <- monahrms1[[1]]
ions      <- as.data.frame(reference$spectra[, c("mz", "ins")])
ions      <- ions[order(ions$mz), ]
ions$ins  <- ions$ins / max(ions$ins)

#### Shared grid and noise ####
mz <- seq(from = min(ions$mz) - 6 * max(sd_values),
          to = max(ions$mz) + 6 * max(sd_values),
          length.out = n) # build x-axis

set.seed(seed)
shared_noise <- rnorm(n, mean = 0, sd = noise_ins)

#### Create one spectrum per peak sd ####
spectra <- lapply(sd_values, function(current_sd) {
  signal <- numeric(n)
  for (j in seq_len(nrow(ions))) {
    signal <- signal + ions$ins[j] * exp(-0.5 * ((mz - ions$mz[j]) / current_sd)^2)
  }

  signal <- signal_height * signal / max(signal)
  clean  <- baseline_ins + signal
  list(peak_sd = current_sd, clean = clean, observed = clean + shared_noise)
})
names(spectra) <- paste0("sd_", sd_values)



#### Export spectra ####
in_view  <- mz >= display_range[1] & mz <= display_range[2]
y_limits <- range(unlist(lapply(spectra, function(x) {c(x$clean[in_view], x$observed[in_view])})))
mz_step  <- diff(range(mz)) / (length(mz) - 1)
intervals_per_min_sd <- min(sd_values) / mz_step

pdf_stem <- paste0("peak_width_comparison_", paste("range_", display_range, collapse = "_"))
pdf_file <- file.path(paste0(pdf_stem, ".pdf"))
pdf(pdf_file, width = 12, height = 10)

tryCatch({
  par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
  for (k in seq_along(spectra)) {
    result <- spectra[[k]]
    plot(mz[in_view], result$observed[in_view], type = "l",
         col = "gray70", xlab = "m/z", ylab = "Intensity",
         main = paste("Peak SD =", result$peak_sd),
         xlim = display_range, ylim = y_limits, xaxs = "i")
    lines(mz[in_view], result$clean[in_view], col = "blue", lwd = 1.5)
    legend("topright", c("Noisy observations", "Clean reference"),
           col = c("gray70", "blue"), lty = 1, lwd = c(1, 1.5),
           bty = "n", cex = 0.8)
  }
}, finally = dev.off())

