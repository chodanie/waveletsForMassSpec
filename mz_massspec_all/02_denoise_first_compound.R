# Denoise the first compound in the monahrms1 library.
library(wavethresh)
library(matter)

#### Simulate the first compound ####
rm(list = ls())
simulation <- new.env()
source("01_simulate_mass_spectra.R", local = simulation)
spectrum <- simulation$spectrum

#### Denoising settings ####
pdf_file              <- "02_first_compound_denoising_by_level.pdf"
csv_file              <- "02_first_compound_goodness_of_fit.csv"
boxplot_file          <- "02_first_compound_goodness_of_fit_boxplots.pdf"
minimum_peak_width_mz <- 0.25
min_prominence        <- 0.02
location_tol          <- 0.60 * simulation$peak_sd

basis <- data.frame(wavelet = c("Haar", "Daubechies-4", "Symlet 4"),
                    filter  = c(1, 4, 4),
                    family  = c("DaubExPhase", "DaubExPhase", "DaubLeAsymm"))
threshold_options <- data.frame(method = c("Universal soft", "Universal hard", "rigrsure soft", "Heursure soft", "Heursure hard"),
                                shrinkage = c("soft", "hard", "soft", "soft", "hard"))

#### Use the simulated spectrum from the 1st script ####
in_view              <- spectrum$mz >= spectrum$mz_window[1] & spectrum$mz <= spectrum$mz_window[2]
x_view               <- spectrum$mz[in_view]
clean_view           <- spectrum$clean[in_view]
noisy_view           <- spectrum$noisy[in_view]
baseline_view        <- spectrum$baseline[in_view]
scaled_signal_height <- simulation$signal_height / spectrum$intensity_scale
mz_step              <- spectrum$mz_step
peak_search_points   <- max(3, 2 * as.integer(floor(simulation$peak_sd / mz_step)) + 1)

#### Detect and match peaks on the scoring window ####
find_peaks <- function(y) {
  scaled <- (y - baseline_view) / scaled_signal_height
  
  if (diff(range(scaled)) < min_prominence) return(integer(0))
  peaks <- withCallingHandlers(findpeaks(scaled, width = peak_search_points, prominence = min_prominence, relheight = 0))
  
  if (length(peaks)) {
    widths <- peakwidths(scaled, peaks, domain = x_view, fmax = 0.5, ref = "prominence")
    peaks <- peaks[is.finite(widths) & widths >= minimum_peak_width_mz]
  }
  as.integer(peaks)
}

truth               <- find_peaks(clean_view)
reference_mz        <- x_view[truth]
reference_midpoints <- head(reference_mz, -1) + diff(reference_mz) / 2

score_curve <- function(y) {
  detected    <- find_peaks(y)
  detected_mz <- x_view[detected]
  nearest_reference <- findInterval(detected_mz, reference_midpoints) + 1
  matched     <- vapply(seq_along(reference_mz), function(k) {
    distances <- abs(detected_mz - reference_mz[k])
    eligible  <- which(nearest_reference == k & distances <= location_tol)
    if (!length(eligible)) return(NA_integer_)
    detected[eligible[which.min(distances[eligible])]]
  }, integer(1))
  
  found         <- !is.na(matched)
  matched_truth <- truth[found]
  matched_peaks <- matched[found]
  peak_height_error   <- NA_real_
  peak_location_error <- NA_real_
  if (any(found)) {
    fitted_heights      <- y[matched_peaks] - baseline_view[matched_peaks]
    true_heights        <- clean_view[matched_truth] - baseline_view[matched_truth]
    peak_height_error   <- mean(abs(fitted_heights - true_heights))
    peak_location_error <- mean(abs(x_view[matched_peaks] - x_view[matched_truth]))
  }
  
  scores <- data.frame(RMSE = sqrt(mean((y - clean_view)^2)),
                       mean_peak_height_error = peak_height_error,
                       mean_peak_location_error_mz = peak_location_error,
                       fake_peaks = length(setdiff(detected, matched_peaks)),
                       matched_peaks = sum(found),
                       true_peaks = length(truth))
  list(y = y, detected = detected, scores = scores)
}

#### Calculate the global cutoffs from each reference level ####
wavelet_transform <- function(x, filter, family) {
  wt          <- wd(x, filter.number = filter, family = family, bc = "periodic")
  levels      <- seq_len(nlevelsWT(wt)) - 1
  details     <- lapply(levels, function(j) accessD(wt, level = j))
  reconstruct <- function(shrunk_details) {
    result <- wt
    for (i in seq_along(levels)) {
      result <- putD(result, level = levels[i], v = shrunk_details[[i]])
    }
    wr(result)
  }
  list(levels = levels, details = details, reconstruct = reconstruct)
}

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

fit_wavelet <- function(filter, family, wavelet) {
  transform  <- wavelet_transform(spectrum$noisy, filter, family)
  details    <- transform$details
  pooled     <- unlist(details, use.names = FALSE)
  sorted_abs <- sort(abs(pooled))
  
  settings <- do.call(rbind, lapply(rev(seq_along(details)), function(i) {
    sigma  <- median(abs(details[[i]])) / 0.6745
    data.frame(wavelet = wavelet, reference_level = transform$levels[i],
               detail_coefficients = length(details[[i]]), estimated_noise_sd = sigma,
               threshold_options, cutoff = global_cutoffs(pooled, sorted_abs, sigma, length(spectrum$noisy)))
  }))
  
  fit_keys    <- paste(settings$shrinkage, sprintf("%.17g", settings$cutoff))
  unique_rows <- which(!duplicated(fit_keys))
  
  unique_fits <- lapply(unique_rows, function(i) {
    cutoff <- settings$cutoff[i]
    hard   <- settings$shrinkage[i] == "hard"
    shrunk <- lapply(details, function(detail) {
      if (hard) return(detail * (abs(detail) >= cutoff))
      sign(detail) * pmax(abs(detail) - cutoff, 0)
    })
    score_curve(transform$reconstruct(shrunk)[in_view])
  })
  fits <- unique_fits[match(fit_keys, fit_keys[unique_rows])]
  list(fits = fits, settings = settings)
}

#### Fit each wavelet and save the four goodness-of-fit measures ####
result <- lapply(seq_len(nrow(basis)), function(i) {
  fit_wavelet(basis$filter[i], basis$family[i], basis$wavelet[i])
})

fits     <- unlist(lapply(result, function(item) item$fits), recursive = F)
settings <- do.call(rbind, lapply(result, function(item) item$settings))
scores   <- do.call(rbind, lapply(fits, function(fit) fit$scores))
metrics  <- data.frame(compound_index = 1, compound = spectrum$name,
                       mz_min = spectrum$mz_window[1], mz_max = spectrum$mz_window[2],
                       settings, scores, row.names = NULL)

write.csv(metrics, csv_file, row.names = F)

#### Export the peak-marked denoising plots by level ####
point_indices <- seq_along(x_view)
bins          <- split(point_indices, (point_indices - 1) %/% ceiling(length(x_view) / 1000))

trace_indices <- function(y) {
  extrema <- unlist(lapply(bins, function(i) i[c(which.min(y[i]), which.max(y[i]))]), use.names = F)
  sort(unique(c(1, extrema, length(y))))
}

export_denoising_plots <- function() {
  noisy_trace <- trace_indices(noisy_view)
  clean_trace <- trace_indices(clean_view)
  y_limits    <- range(noisy_view, clean_view, vapply(fits, function(fit) range(fit$y), numeric(2)))
  levels      <- sort(unique(metrics$reference_level), decreasing = T)
  
  plot_rows <- nrow(basis)
  plot_cols <- nrow(threshold_options)
  pdf(pdf_file, width = 4 * plot_cols, height = 10.5, title = paste(spectrum$name, "denoising by reference level"))
  on.exit(dev.off(), add = T)
  par(mfrow = c(plot_rows, plot_cols), mar = c(3.2, 3.9, 3.5, 0.8), oma = c(0.6, 0, 6.3, 0), mgp = c(2.1, 0.65, 0), tcl = -0.24, las = 1)
  
  for (level in levels) {
    for (i in which(metrics$reference_level == level)) {
      fit     <- fits[[i]]
      score   <- fit$scores
      indices <- trace_indices(fit$y)
      
      plot(spectrum$mz_window, y_limits, type = "n", xlim = spectrum$mz_window, ylim = y_limits, xlab = "m/z", ylab = "Normalized intensity", xaxs = "i")
      lines(x_view[noisy_trace], noisy_view[noisy_trace], col = "grey62", lwd = 0.65)
      lines(x_view[clean_trace], clean_view[clean_trace], col = "#275DAB", lwd = 2.6)
      lines(x_view[indices], fit$y[indices], col = "#e7b316", lwd = 1.25)
      points(x_view[truth], clean_view[truth], pch = 17, col = "#C34035", cex = 0.80)
      points(x_view[fit$detected], fit$y[fit$detected], pch = 1, col = "#4C9C36", cex = 0.86)
      
      title(main = paste(metrics$wavelet[i], metrics$method[i], sep = ";  "), line = 2.35, cex.main = 1.00)
      mtext(sprintf("RMSE %.4f;   Fake peaks %d", score$RMSE, score$fake_peaks),
            side = 3, line = 1.25, cex = 0.72)
      mtext(sprintf("Height error %.4f;   Location error %.4f m/z",
                    score$mean_peak_height_error, score$mean_peak_location_error_mz),
            side = 3, line = 0.30, cex = 0.72)
    }
    
    mtext(sprintf("WaveThresh reference level %d;  %s", level, spectrum$name),
          side = 3, outer = T, line = 3.6, font = 2, cex = 1.24)
    mtext(sprintf("AR(1) noise SD %g;   m/z %g to %g;   Minimum peak width %.2f m/z",
                  simulation$overall_noise_sd, spectrum$mz_window[1], spectrum$mz_window[2], minimum_peak_width_mz),
          side = 3, outer = T, line = 2.35, cex = 0.90)
    mtext("Gray = noisy;   Blue = clean;   Orange = denoised;   Triangles = true peaks;   Circles = all detections",
          side = 3, outer = T, line = 1.13, cex = 0.85)
  }
}

export_denoising_plots()

#### Export the four goodness-of-fit boxplots by level ####
export_goodness_boxplots <- function() {
  metric_names     <- c("RMSE", "mean_peak_height_error", "mean_peak_location_error_mz", "fake_peaks")
  titles           <- c("RMSE", "Mean peak-height error", "Mean peak-location error", "Fake peaks")
  units            <- c("Normalized intensity", "Normalized intensity", "m/z", "Count")
  reference_levels <- sort(unique(metrics$reference_level))
  level_groups     <- factor(metrics$reference_level, levels = reference_levels)
  at               <- seq_along(reference_levels)
  
  dot_palette <- rbind(c("#9ccff4", "#ebc888", "#a5ecaf", "#cc8ffa", "#f4b0b7"),
                       c("#2192e6", "#dda234", "#33d34c", "#900cf3", "#d51e32"),
                       c("#1367a6", "#b7821f", "#1a7828", "#6f09bc", "#911422"))
  wavelet_id <- match(metrics$wavelet, basis$wavelet)
  method_id <- match(metrics$method, threshold_options$method)
  dot_colors <- dot_palette[cbind(wavelet_id, method_id)]
  colors_by_level <- split(dot_colors, level_groups)
  legend_labels <- outer(basis$wavelet, threshold_options$method, paste, sep = " - ")
  
  pdf(boxplot_file, width = 14, height = 9.7, title = paste(spectrum$name, "goodness of fit by reference level"))
  on.exit(dev.off(), add = T)
  layout(matrix(c(1, 2, 3, 4, 5, 5), nrow = 3, byrow = T), heights = c(1, 1, 0.23))
  par(mar = c(4.4, 4.8, 2.5, 1.1), oma = c(0, 0, 5.4, 0),
      mgp = c(2.7, 0.7, 0), tcl = -0.25, las = 1)
  
  for (i in seq_along(metric_names)) {
    groups <- split(metrics[[metric_names[i]]], level_groups)
    values <- lapply(groups, function(y) y[is.finite(y)])
    y_limits <- if (any(lengths(values))) range(unlist(values, use.names = F)) else c(0, 1)
    
    boxplot(values, main = titles[i], xlab = "level", ylab = units[i],
            xaxt = "n", ylim = y_limits, outline = F,
            col = "#f5f9fc", border = "#bed7ed", medcol = "#96bfe3", medlwd = 2, boxwex = 0.58)
    axis(1, at = at, labels = reference_levels, cex.axis = 0.85)
    
    for (j in at) {
      offsets <- seq(-0.34, 0.34, length.out = length(groups[[j]]))
      points(j + offsets, groups[[j]], pch = 16, cex = 0.98, col = colors_by_level[[j]])
    }
  }
  
  mtext(paste("Goodness of fit by level; ", spectrum$name), outer = T, line = 2.9, font = 2, cex = 1.3)
  mtext(sprintf("%d fits per level;  Peak errors use matched peaks only", nrow(basis) * nrow(threshold_options)),
        outer = T, line = 1.4, cex = 0.92)
  
  par(mar = rep(0, 4))
  plot.new()
  legend("center", legend = as.vector(legend_labels), ncol = nrow(threshold_options),
         pch = 16, col = as.vector(dot_palette), cex = 1.12, pt.cex = 1.2,
         bty = "n", x.intersp = 0.72)
}

export_goodness_boxplots()
