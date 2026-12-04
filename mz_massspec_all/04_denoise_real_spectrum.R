# Compare all wavelet and threshold combinations on Fiedler spectrum 01.
# MALDIquant example data from Fiedler et al. (2009), doi:10.1158/1078-0432.CCR-08-2701.
library(MALDIquant)
library(wavethresh)

#### Settings ####
spectrum_windows <- data.frame(spectrum_number = 1, mz_min = 6250, mz_max = 6750)
n_grid           <- 2^18
reference_level  <- 10
pdf_file         <- "04_real_massspec_all_methods.pdf"

basis <- data.frame(wavelet = c("Haar", "Daubechies-4", "Symlet 4"),
                    filter  = c(1, 4, 4),
                    family  = c("DaubExPhase", "DaubExPhase", "DaubLeAsymm"))

threshold_options <- data.frame(method = c("Universal soft", "Universal hard", "rigrsure soft", "Heursure soft", "Heursure hard"),
                                shrinkage = c("soft", "hard", "soft", "soft", "hard"))

data("fiedler2009subset", package = "MALDIquant")

#### Wavelet thresholding ####
global_cutoffs <- function(pooled, sorted_abs, sigma_hat, n) {
  if (sigma_hat == 0) return(rep(0, 5))
  universal <- sqrt(2 * log(n)) * sigma_hat
  squared   <- (sorted_abs / sigma_hat)^2
  k         <- seq_along(squared)
  m         <- length(squared)
  risk      <- m - 2 * k + cumsum(squared) + (m - k) * squared
  sure      <- sigma_hat * sqrt(squared[which.min(risk)])
  
  heursure_universal <- sigma_hat * sqrt(2 * log(m))
  energy             <- mean((pooled / sigma_hat)^2) - 1
  boundary           <- log2(m)^(3 / 2) / sqrt(m)
  heursure           <- if (energy < boundary) heursure_universal else min(sure, heursure_universal)
  c(universal, universal, sure, heursure, heursure)
}

fit_wavelet <- function(y, wavelet) {
  wt      <- wd(y, filter.number = wavelet$filter, family = wavelet$family, bc = "periodic")
  levels  <- seq_len(nlevelsWT(wt)) - 1
  details <- lapply(levels, function(level) accessD(wt, level = level))
  ref     <- details[[match(reference_level, levels)]]
  pooled  <- unlist(details, use.names = FALSE)
  sigma   <- median(abs(ref)) / 0.6745
  
  settings <- data.frame(wavelet = wavelet$wavelet, reference_level = reference_level,
                         detail_coefficients = length(ref), estimated_noise_sd = sigma,
                         threshold_options,
                         cutoff = global_cutoffs(pooled, sort(abs(pooled)), sigma, length(y)))
  
  denoised <- lapply(seq_len(nrow(settings)), function(i) {
    cutoff <- settings$cutoff[i]
    hard   <- settings$shrinkage[i] == "hard"
    result <- wt
    for (j in seq_along(levels)) {
      detail <- details[[j]]
      shrunk <- if (hard) detail * (abs(detail) >= cutoff) else sign(detail) * pmax(abs(detail) - cutoff, 0)
      result <- putD(result, level = levels[j], v = shrunk)
    }
    wr(result)
  })
  names(denoised) <- settings$method
  list(denoised = denoised, settings = settings)
}

#### Normalize and denoise ####
denoise_spectrum <- function(spectrum_number, mz_window) {
  profile         <- fiedler2009subset[[spectrum_number]]
  profile_mz      <- mass(profile)
  in_window       <- profile_mz >= mz_window[1] & profile_mz <= mz_window[2]
  measured_mz     <- profile_mz[in_window]
  measured_signal <- intensity(profile)[in_window]
  
  grid_mz         <- seq(from = mz_window[1], to = mz_window[2], length.out = n_grid)
  interpolated    <- approx(measured_mz, measured_signal, xout = grid_mz, method = "linear", rule = 2)$y
  intensity_scale <- max(interpolated)
  observed        <- interpolated / intensity_scale
  
  fits        <- lapply(seq_len(nrow(basis)), function(i) fit_wavelet(observed, basis[i, , drop = FALSE]))
  names(fits) <- basis$wavelet
  
  window_span       <- diff(mz_window)
  recorded_step     <- median(diff(measured_mz))
  background_points <- 2 * as.integer(floor(0.025 * window_span / recorded_step)) + 1
  background        <- runmed(measured_signal, background_points, endrule = "median")
  above_background  <- measured_signal - background
  peak_index        <- which.max(above_background)
  peak_distance     <- abs(measured_mz - measured_mz[peak_index])
  noise_region      <- peak_distance >= 0.025 * window_span & peak_distance <= 0.20 * window_span
  peak_snr          <- above_background[peak_index] / mad(above_background[noise_region])
  
  settings <- data.frame(spectrum_number = spectrum_number, do.call(rbind, lapply(fits, function(fit) fit$settings)), row.names = NULL)
  list(spectrum_number = spectrum_number, mz_window = mz_window, grid_mz = grid_mz,
       measured_mz = measured_mz, measured_normalized = measured_signal / intensity_scale,
       observed = observed, denoised = lapply(fits, function(fit) fit$denoised),
       peak_mz = measured_mz[peak_index], peak_snr = peak_snr, settings = settings)
}

#### Denoising ####
plot_comparison <- function(fit, wavelet, full_y) {
  grid_mz   <- fit$grid_mz
  mz_window <- fit$mz_window
  curves    <- c(list("Measured input, normalized" = fit$observed), fit$denoised[[wavelet]])
  colors    <- c("#374151", "#1965A3", "#AA680B", "#168469", "#8352AA", "#BC5440")
  
  bins  <- split(seq_along(grid_mz), (seq_along(grid_mz) - 1) %/% ceiling(length(grid_mz) / 1000))
  trace <- lapply(curves, function(y) {
    extrema <- unlist(lapply(bins, function(i) i[c(which.min(y[i]), which.max(y[i]))]), use.names = F)
    sort(unique(c(1, extrema, length(y))))
  })
  
  par(mfrow = c(3, 2), mar = c(3.4, 4.7, 2.1, 0.9),
      oma = c(1.9, 0.25, 6.3, 0.25), mgp = c(2.7, 0.65, 0), tcl = -0.24, las = 1)
  
  for (i in seq_along(curves)) {
    plot(range(grid_mz), full_y, type = "n", xlab = "m/z", ylab = "Normalized intensity",
         xlim = mz_window, ylim = full_y, main = names(curves)[i], xaxs = "i")
    if (i > 1) lines(grid_mz[trace[[1]]], fit$observed[trace[[1]]], col = "#BBC4CB", lwd = 0.70)
    lines(grid_mz[trace[[i]]], curves[[i]][trace[[i]]], col = colors[i], lwd = if (i == 1) 0.85 else 1.25)
  }
  
  mtext(sprintf("%s", wavelet), side = 3, outer = TRUE, line = 4.10, font = 2, cex = 1.38)
  mtext(sprintf("WaveThresh reference level %d | %s grid points", reference_level, format(length(grid_mz), big.mark = ",", scientific = F)), side = 3, outer = T, line = 1.35, cex = 0.94)
  mtext("Gray = normalized measured input; Colored lines = denoised", side = 1, outer = TRUE, line = 0.38, cex = 0.90)
}

#### Run and export the comparison ####
real_spectrum_fits <- lapply(seq_len(nrow(spectrum_windows)), function(i) {
  denoise_spectrum(spectrum_windows$spectrum_number[i], c(spectrum_windows$mz_min[i], spectrum_windows$mz_max[i]))
})
names(real_spectrum_fits) <- sprintf("fiedler_%02d", spectrum_windows$spectrum_number)
fit_settings <- do.call(rbind, lapply(real_spectrum_fits, function(fit) fit$settings))
rownames(fit_settings) <- NULL

export_report <- function(fits, path) {
  pdf(path, width = 13, height = 9.4)
  on.exit(dev.off())
  for (fit in fits) {
    full_y <- range(fit$observed, unlist(fit$denoised, use.names = F))
    for (wavelet in names(fit$denoised)) plot_comparison(fit, wavelet, full_y)
  }
}

export_report(real_spectrum_fits, pdf_file)
