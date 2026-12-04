# Simulate and denoise 500 monahrms1 compounds at WaveThresh reference level 10.
library(mzrtsim)
library(stats)
library(wavethresh)
library(matter)
library(grDevices)
library(parallel)
rm(list = ls())

#### Settings ####
compound_count      <- 500
sample_seed         <- 1004
reference_level     <- 10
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
minimum_peak_width_mz <- 0.25
min_prominence        <- 0.02
location_tol          <- 0.60 * peak_sd

metrics_file   <- "03_goodness_of_fit.csv"
summary_file   <- "03_goodness_of_fit_mean_sd.csv"
summary_pdf    <- "03_goodness_of_fit_mean_sd.pdf"
spectra_folder <- "03_denoised_spectra"

basis <- data.frame(wavelet = c("Haar", "Daubechies-4", "Symlet 4"),
                    filter  = c(1, 4, 4),
                    family  = c("DaubExPhase", "DaubExPhase", "DaubLeAsymm"))

threshold_options <- data.frame( method = c("Universal soft", "Universal hard", "rigrsure soft", "Heursure soft", "Heursure hard"),
                                 shrinkage = c("soft", "hard", "soft", "soft", "hard"))

dot_palette <- rbind(c("#2192e6", "#dda234", "#33d34c", "#900cf3", "#d51e32"),
                     c("#2192e6", "#dda234", "#33d34c", "#900cf3", "#d51e32"),
                     c("#2192e6", "#dda234", "#33d34c", "#900cf3", "#d51e32"))

metric_labels <- c(RMSE = "RMSE", mean_peak_height_error = "Mean peak-height error",
                   mean_peak_location_error_mz = "Mean peak-location error", fake_peaks = "Fake peaks")

metric_units  <- c(RMSE = "Normalized intensity", mean_peak_height_error = "Normalized intensity",
                   mean_peak_location_error_mz = "m/z", fake_peaks = "Count")

#### Sample one library entry per compound ####
data("monahrms1", package = "mzrtsim", envir = environment())

ion_library <- lapply(monahrms1, function(reference) {
  ions <- as.data.frame(reference$spectra[, c("mz", "ins"), drop = FALSE])
  ions <- ions[is.finite(ions$mz) & ions$mz > 0 & is.finite(ions$ins) & ions$ins >= 0, ]
  if (!any(ions$ins > 0)) return(ions[FALSE, ])
  ions[order(ions$mz), ]
})

sample_compounds <- function(size, seed) {
  keys    <- vapply(monahrms1, function(reference) reference$inchikey[1], character(1))
  usable  <- which(vapply(ion_library, nrow, integer(1)) > 0 & grepl("^[A-Z]{14}-[A-Z]{10}-[A-Z]$", keys))
  entries <- split(usable, keys[usable])
  
  set.seed(seed)
  sampled <- sample(names(entries), size)
  indices <- vapply(entries[sampled], function(i) i[sample.int(length(i), 1)], integer(1))
  data.frame(compound_index = unname(indices), inchikey = sampled,
             noise_seed = sample.int(.Machine$integer.max, size))
}

#### Simulate a clean reference and an AR(1) observation ####
simulate_spectrum <- function(compound_index, noise_seed) {
  ions     <- ion_library[[compound_index]]
  ions$ins <- ions$ins / max(ions$ins)
  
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
  
  position        <- pmin(1, pmax(0, (mz - mz_window[1]) / window_width_mz))
  baseline_weight <- expm1(3 * (1 - position)) / expm1(3)
  baseline        <- baseline_right + (baseline_left - baseline_right) * baseline_weight
  clean           <- baseline + signal_height * signal / max(signal)
  relative_sd     <- noise_left + (noise_right - noise_left) * position
  local_sd        <- overall_noise_sd * relative_sd / sqrt(mean(relative_sd^2))
  rho             <- exp(-mz_step / correlation_length)
  
  set.seed(sample_seed)
  z           <- rnorm(n)
  innovations <- sqrt(1 - rho^2) * z
  innovations[1] <- z[1]
  ar_noise    <- as.numeric(filter(innovations, rho, method = "recursive"))
  noisy       <- pmax(clean + local_sd * ar_noise, 0)
  intensity_scale <- max(clean, noisy)
  
  list(name = monahrms1[[compound_index]]$name, mz = mz, mz_step = mz_step,
       mz_window = mz_window, reference_ion_count = nrow(ions), intensity_scale = intensity_scale,
       clean = clean / intensity_scale, noisy = noisy / intensity_scale,
       baseline = baseline / intensity_scale)
}

#### Detect and match peaks on the window ####
make_peak_scorer <- function(mz, clean, baseline, mz_step, scaled_signal_height) {
  search_points <- max(3, 2 * as.integer(floor(peak_sd / mz_step)) + 1)
  find_peaks <- function(y) {
    scaled <- (y - baseline) / scaled_signal_height
    if (diff(range(scaled)) < min_prominence) return(integer(0))
    
    peaks <- withCallingHandlers(
      findpeaks(scaled, width = search_points, prominence = min_prominence, relheight = 0),
      warning = function(w) {
        if (identical(conditionMessage(w), "no non-missing arguments to max; returning -Inf")) {
          invokeRestart("muffleWarning")
        }
      }
    )
    if (length(peaks)) {
      widths <- peakwidths(scaled, peaks, domain = mz, fmax = 0.5, ref = "prominence")
      peaks  <- peaks[is.finite(widths) & widths >= minimum_peak_width_mz]
    }
    as.integer(peaks)
  }
  
  truth        <- find_peaks(clean)
  reference_mz <- mz[truth]
  midpoints    <- head(reference_mz, -1) + diff(reference_mz) / 2
  
  score_curve <- function(y) {
    detected    <- find_peaks(y)
    detected_mz <- mz[detected]
    nearest     <- findInterval(detected_mz, midpoints) + 1
    matched <- vapply(seq_along(reference_mz), function(k) {
      distances <- abs(detected_mz - reference_mz[k])
      eligible  <- which(nearest == k & distances <= location_tol)
      if (!length(eligible)) return(NA_integer_)
      detected[eligible[which.min(distances[eligible])]]
    }, integer(1))
    
    found         <- !is.na(matched)
    matched_truth <- truth[found]
    matched_peaks <- matched[found]
    height_error  <- location_error <- NA_real_
    if (any(found)) {
      fitted_heights <- y[matched_peaks] - baseline[matched_peaks]
      true_heights   <- clean[matched_truth] - baseline[matched_truth]
      height_error   <- mean(abs(fitted_heights - true_heights))
      location_error <- mean(abs(mz[matched_peaks] - mz[matched_truth]))
    }
    
    scores <- data.frame(RMSE = sqrt(mean((y - clean)^2)),
                         mean_peak_height_error = height_error,
                         mean_peak_location_error_mz = location_error,
                         fake_peaks = length(setdiff(detected, matched_peaks)),
                         matched_peaks = sum(found), true_peaks = length(truth))
    list(y = y, detected = detected, scores = scores)
  }
  
  list(truth = truth, score_curve = score_curve)
}

#### Estimate noise at level 10 and apply thresholds ####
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

fit_wavelet <- function(noisy, in_view, score_curve, wavelet) {
  wt       <- wd(noisy, filter.number = wavelet$filter, family = wavelet$family, bc = "periodic")
  levels   <- seq_len(nlevelsWT(wt)) - 1
  details  <- lapply(levels, function(level) accessD(wt, level = level))
  ref      <- details[[match(reference_level, levels)]]
  pooled   <- unlist(details, use.names = FALSE)
  sigma    <- median(abs(ref)) / 0.6745
  settings <- data.frame(wavelet = wavelet$wavelet, reference_level = reference_level,
                         detail_coefficients = length(ref), estimated_noise_sd = sigma,
                         threshold_options,
                         cutoff = global_cutoffs(pooled, sort(abs(pooled)), sigma, length(noisy)))
  
  fit_keys    <- paste(settings$shrinkage, sprintf("%.17g", settings$cutoff))
  unique_rows <- which(!duplicated(fit_keys))
  unique_fits <- lapply(unique_rows, function(i) {
    cutoff <- settings$cutoff[i]
    hard   <- settings$shrinkage[i] == "hard"
    result <- wt
    for (j in seq_along(levels)) {
      detail <- details[[j]]
      shrunk <- if (hard) detail * (abs(detail) >= cutoff) else sign(detail) * pmax(abs(detail) - cutoff, 0)
      result <- putD(result, level = levels[j], v = shrunk)
    }
    score_curve(wr(result)[in_view])
  })
  
  list(fits = unique_fits[match(fit_keys, fit_keys[unique_rows])], settings = settings)
}

#### Export one PDF per compound ####
export_compound_plot <- function(path, compound, mz_window, mz, noisy, clean, truth, fits, settings) {
  positions <- seq_along(mz)
  bins <- split(positions, (positions - 1) %/% ceiling(length(mz) / 600))
  
  trace_indices <- function(y) {
    extrema <- unlist(lapply(bins, function(i) i[c(which.min(y[i]), which.max(y[i]))]), use.names = FALSE)
    sort(unique(c(1, extrema, length(y))))
  }
  
  noisy_trace <- trace_indices(noisy)
  clean_trace <- trace_indices(clean)
  y_limits    <- range(noisy, clean, vapply(fits, function(fit) range(fit$y), numeric(2)))
  name_width  <- 90
  
  name_lines <- unlist(lapply(strwrap(compound, width = name_width), function(line) {
    starts   <- seq.int(1, nchar(line), by = name_width)
    substring(line, starts, starts + name_width - 1)
  }), use.names = FALSE)
  
  cairo_pdf(path, width = 4 * nrow(threshold_options), height = 10.5)
  on.exit(dev.off(), add = TRUE)
  par(mfrow = c(nrow(basis), nrow(threshold_options)), mar = c(3.2, 3.9, 3.45, 0.8),
      oma = c(1.6, 0, 5.6 + (length(name_lines) - 1) * 1.35, 0),
      mgp = c(2.1, 0.65, 0), tcl = -0.24, las = 1)
  
  for (i in seq_along(fits)) {
    fit <- fits[[i]]
    score <- fit$scores
    indices <- trace_indices(fit$y)
    plot(mz_window, y_limits, type = "n", xlim = mz_window, ylim = y_limits, xlab = "m/z", ylab = "Normalized intensity", xaxs = "i")
    lines(mz[noisy_trace], noisy[noisy_trace], col = "gray66", lwd = 0.6)
    lines(mz[clean_trace], clean[clean_trace], col = "#417AD2", lwd = 2.5)
    lines(mz[indices], fit$y[indices], col = "#D48412", lwd = 1.35)
    points(mz[truth], clean[truth], pch = 17, col = "#BD473C", cex = 0.85)
    points(mz[fit$detected], fit$y[fit$detected], pch = 1, col = "#489924", cex = 0.92)
    title(main = paste(settings$wavelet[i], settings$method[i], sep = " | "), line = 2.28)
    mtext(sprintf("RMSE %.4f;  Fake peaks %d", score$RMSE, score$fake_peaks), side = 3, line = 1.16, cex = 0.67)
    mtext(sprintf("Height error %.4f;  Location error %.4f m/z", score$mean_peak_height_error, score$mean_peak_location_error_mz), side = 3, line = 0.19, cex = 0.67)
  }
  
  mtext(name_lines, outer = TRUE, side = 3, line = 2.6 + (length(name_lines) - seq_along(name_lines)) * 1.35, font = 2, cex = 1.34)
  mtext(sprintf("WaveThresh reference level %d;  AR(1) noise SD %g;  m/z %g to %g", reference_level, overall_noise_sd, mz_window[1], mz_window[2]), outer = TRUE, side = 3, line = 1.25, cex = 0.94)
  mtext("Gray = noisy;  Blue = clean;  Gold = denoised;  Triangles = reference peaks;  Circles = all detections", outer = TRUE, side = 1, line = 0.35, cex = 0.87)
}

#### Denoise compounds ####
analyze_compound <- function(selection, sample_order) {
  spectrum <- simulate_spectrum(selection$compound_index, selection$noise_seed)
  in_view  <- spectrum$mz >= spectrum$mz_window[1] & spectrum$mz <= spectrum$mz_window[2]
  mz       <- spectrum$mz[in_view]
  clean    <- spectrum$clean[in_view]
  noisy    <- spectrum$noisy[in_view]
  scorer   <- make_peak_scorer(mz, clean, spectrum$baseline[in_view], spectrum$mz_step, signal_height / spectrum$intensity_scale)
  
  results  <- lapply(seq_len(nrow(basis)), function(i) {
    fit_wavelet(spectrum$noisy, in_view, scorer$score_curve, basis[i, ])
  })
  
  fits     <- unlist(lapply(results, function(result) result$fits), recursive = FALSE)
  settings <- do.call(rbind, lapply(results, function(result) result$settings))
  scores   <- do.call(rbind, lapply(fits, function(fit) fit$scores))
  
  file_name <- gsub("[^A-Za-z0-9]+", "_", spectrum$name)
  plot_file <- file.path(spectra_folder, sprintf("%03d_%s.pdf", sample_order, substr(file_name, 1, 90)))
  # export_compound_plot(plot_file, spectrum$name, spectrum$mz_window, mz, noisy, clean, scorer$truth, fits, settings)
  
  data.frame(sample_order = sample_order, compound = spectrum$name,
             mz_min = spectrum$mz_window[1], mz_max = spectrum$mz_window[2],
             settings, scores, plot_file = plot_file, row.names = NULL)
}

#### Summarize evaluations across compounds ####
summarize_goodness_of_fit <- function(metrics) {
  groups <- split(metrics, list(method = factor(metrics$method, levels = threshold_options$method),
                                wavelet = factor(metrics$wavelet, levels = basis$wavelet)))
  summaries <- lapply(names(metric_labels), function(metric) {
    do.call(rbind, lapply(groups, function(group) {
      values <- group[[metric]]
      values <- values[is.finite(values)]
      data.frame(metric = metric, wavelet = group$wavelet[1], method = group$method[1],
                 n_compounds = length(values), mean = if (length(values)) mean(values) else NA_real_,
                 sd = sd(values))
    }))
  })
  summary <- do.call(rbind, summaries)
  rownames(summary) <- NULL
  summary
}

#### Export mean and SD by wavelet ####
export_mean_sd <- function(summary, size) {
  metrics        <- names(metric_labels)
  methods        <- threshold_options$method
  method_at      <- seq_along(methods)
  xlim           <- c(0.5, length(methods) + 0.5)
  wavelet_offset <- seq(-0.23, 0.23, length.out = nrow(basis))
  wavelet_pch    <- c(21, 24, 22)
  method_colors  <- dot_palette[1, ]
  band_colors    <- adjustcolor(method_colors, alpha.f = 0.07)
  
  pdf(summary_pdf, width = 14.5, height = 11.4, version = "1.4", title = "Goodness of fit by wavelet")
  on.exit(dev.off(), add = TRUE)
  layout(matrix(seq_len(length(metrics) + 2), ncol = 1), heights = c(0.24, rep(1, length(metrics)), 0.24))
  par(oma = c(1.70, 0.45, 5.55, 0.45), mgp = c(2.8, 0.68, 0), tcl = -0.24, las = 1, cex = 0.95)
  
  par(mar = c(0.35, 5, 0.15, 1))
  plot.new()
  plot.window(xlim = xlim, ylim = c(0, 1), xaxs = "i", yaxs = "i")
  rect(method_at - 0.5, 0, method_at + 0.5, 1, col = band_colors, border = NA)
  text(method_at, 0.5, methods, col = "black", font = 2, cex = 1.35)
  
  par(mar = c(0.26, 5, 1.36, 1))
  for (metric in metrics) {
    selected <- summary[summary$metric == metric, ]
    spread   <- ifelse(is.finite(selected$sd), selected$sd, 0)
    ylim     <- if (any(is.finite(selected$mean))) {
      range(c(selected$mean - spread, selected$mean + spread), finite = TRUE)
    } else c(0, 1)
    
    plot(NA_real_, NA_real_, type = "n", axes = FALSE, xlab = "", ylab = metric_units[[metric]], xlim = xlim, ylim = ylim, xaxs = "i")
    limits <- par("usr")
    rect(method_at - 0.5, limits[3], method_at + 0.5, limits[4], col = band_colors, border = NA)
    abline(h = axTicks(2), col = "#DCE4EA", lwd = 0.7)
    axis(2, cex.axis = 0.90)
    box(col = "#8795A1")
    title(main = metric_labels[[metric]], adj = 0, line = 0.34, cex.main = 1.1)
    
    for (i in seq_len(nrow(basis))) {
      values <- selected[selected$wavelet == basis$wavelet[i], ]
      values <- values[match(methods, values$method), ]
      x      <- method_at + wavelet_offset[i]
      bars   <- is.finite(values$sd) & values$sd > 0
      
      if (any(bars)) {
        arrows(x[bars], values$mean[bars] - values$sd[bars], x[bars], values$mean[bars] + values$sd[bars], angle = 90, code = 3, length = 0.055, lwd = 1.45, col = "black")
      }
      points(x, values$mean, pch = wavelet_pch[i], bg = "black", col = "black", cex = 1.82, lwd = 1.05)
    }
  }
  
  par(mar = rep(0, 4))
  plot.new()
  legend("center", legend = basis$wavelet, horiz = TRUE, pch = wavelet_pch, col = "black", pt.bg = "black", bty = "n", cex = 1.03, pt.cex = 1.60)
  mtext("Goodness of fit by wavelet", outer = TRUE, side = 3, line = 3.40, font = 2, cex = 1.45)
  mtext(sprintf("%d compounds; WaveThresh reference level %d; Mean ± 1 SD", size, reference_level), outer = TRUE, side = 3, line = 1.65, cex = 0.95)
  mtext("Peak-error summaries use compounds with matched peaks", outer = TRUE, side = 1, line = 0.52, cex = 0.86)
}

#### Run and save the outputs ####
run_study <- function(size = compound_count) {
  selected <- sample_compounds(size, sample_seed)
  dir.create(spectra_folder, showWarnings = FALSE)
  workers <- suppressWarnings(as.integer(Sys.getenv("NSLOTS", unset = "1")))
  if (is.na(workers) || workers < 1) workers <- 1
  
  results <- mclapply(seq_len(size), function(i) analyze_compound(selected[i, ], i), mc.cores = workers, mc.preschedule = FALSE, mc.set.seed = FALSE)
  metrics <- do.call(rbind, results)
  summary <- summarize_goodness_of_fit(metrics)
  write.csv(metrics, metrics_file, row.names = FALSE)
  write.csv(summary, summary_file, row.names = FALSE)
  export_mean_sd(summary, size)
  invisible(metrics)
}

metrics <- run_study()
