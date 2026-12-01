# Adapted from the project author's existing implementation.
# Provenance: RNAseq_pipeline5a_mfuzz.R
# See docs/algorithm-provenance.md for changes and interpretation.

calc_derivative <- function(y, dt = 1, method = "central") {
    n <- length(y)
    dy <- numeric(n)
    if (method == "central") {
        for (i in 2:(n - 1)) {
            dy[i] <- (y[i + 1] - y[i - 1])/(2 * dt)
        }
        dy[1] <- (y[2] - y[1])/dt
        dy[n] <- (y[n] - y[n - 1])/dt
    }
    else if (method == "forward") {
        for (i in 1:(n - 1)) {
            dy[i] <- (y[i + 1] - y[i])/dt
        }
        dy[n] <- dy[n - 1]
    }
    else if (method == "backward") {
        dy[1] <- (y[2] - y[1])/dt
        for (i in 2:n) {
            dy[i] <- (y[i] - y[i - 1])/dt
        }
    }
    return(dy)
}

dtw_core <- function(x, y, window = NULL) {
    n <- length(x)
    m <- length(y)
    D <- matrix(Inf, n + 1, m + 1)
    D[1, 1] <- 0
    d <- matrix(0, n, m)
    for (i in 1:n) {
        for (j in 1:m) {
            d[i, j] <- (x[i] - y[j])^2
        }
    }
    for (i in 1:n) {
        if (!is.null(window)) {
            j_start <- max(1, round(i * m/n) - window)
            j_end <- min(m, round(i * m/n) + window)
        }
        else {
            j_start <- 1
            j_end <- m
        }
        for (j in j_start:j_end) {
            D[i + 1, j + 1] <- d[i, j] + min(D[i, j + 1], D[i + 1, j], D[i, j])
        }
    }
    path_i <- c(n)
    path_j <- c(m)
    i <- n
    j <- m
    while (i > 1 || j > 1) {
        if (i == 1) {
            j <- j - 1
        }
        else if (j == 1) {
            i <- i - 1
        }
        else {
            candidates <- c(D[i, j + 1], D[i + 1, j], D[i, j])
            which_min <- which.min(candidates)
            if (which_min == 1) {
                i <- i - 1
            }
            else if (which_min == 2) {
                j <- j - 1
            }
            else {
                i <- i - 1
                j <- j - 1
            }
        }
        path_i <- c(i, path_i)
        path_j <- c(j, path_j)
    }
    dtw_distance <- sqrt(D[n + 1, m + 1])
    path_length <- length(path_i)
    normalized_distance <- dtw_distance/sqrt(path_length)
    return(list(distance = dtw_distance, normalized_distance = normalized_distance, path_i = path_i, path_j = path_j, 
        path_length = path_length, cost_matrix = D[-1, -1], local_cost = d))
}

calc_path_deviation <- function(path_i, path_j, n, m) {
    j_expected <- path_i * m/n
    deviations <- abs(path_j - j_expected)
    mean_deviation <- mean(deviations)
    max_possible_deviation <- max(m, n)/2
    normalized_deviation <- min(mean_deviation/max_possible_deviation, 1)
    return(list(deviation = normalized_deviation, mean_raw_deviation = mean_deviation, max_deviation = max(deviations), 
        path_length = length(path_i)))
}

calc_ddtw_metrics <- function(center_A, center_B, t, n_interp = COST_PARAMS$interp_points, dtw_window = COST_PARAMS$dtw_window, 
    deriv_method = COST_PARAMS$derivative_method) {
    t_range <- range(t)
    t_fine <- seq(t_range[1], t_range[2], length.out = n_interp)
    dt <- t_fine[2] - t_fine[1]
    spline_A <- splinefun(t, center_A, method = "natural")
    spline_B <- splinefun(t, center_B, method = "natural")
    z_A <- spline_A(t_fine)
    z_B <- spline_B(t_fine)
    dz_A <- calc_derivative(z_A, dt, method = deriv_method)
    dz_B <- calc_derivative(z_B, dt, method = deriv_method)
    ddtw_result <- dtw_core(dz_A, dz_B, window = dtw_window)
    dz_range_A <- max(dz_A) - min(dz_A)
    dz_range_B <- max(dz_B) - min(dz_B)
    max_deriv_range <- max(dz_range_A, dz_range_B, 1e-06)
    shape_dist <- min(ddtw_result$normalized_distance/(max_deriv_range + 1e-06), 1)
    path_dev <- calc_path_deviation(ddtw_result$path_i, ddtw_result$path_j, n_interp, n_interp)
    phase_dist <- path_dev$deviation
    range_A <- max(center_A) - min(center_A)
    range_B <- max(center_B) - min(center_B)
    amp_dist <- abs(range_A - range_B)/(range_A + range_B + 1e-10)
    pearson_r <- cor(center_A, center_B)
    deriv_r <- cor(dz_A, dz_B)
    cost <- COST_PARAMS$w_shape * shape_dist + COST_PARAMS$w_amp * amp_dist + COST_PARAMS$w_phase * phase_dist
    return(list(shape_dist = shape_dist, amp_dist = amp_dist, phase_dist = phase_dist, cost = cost, ddtw_distance = ddtw_result$distance, 
        ddtw_normalized = ddtw_result$normalized_distance, path_length = ddtw_result$path_length, mean_path_deviation = path_dev$mean_raw_deviation, 
        max_path_deviation = path_dev$max_deviation, range_A = range_A, range_B = range_B, pearson_r = pearson_r, 
        deriv_r = deriv_r, dtw_path = list(i = ddtw_result$path_i, j = ddtw_result$path_j), derivatives = list(dz_A = dz_A, 
            dz_B = dz_B), interpolated = list(z_A = z_A, z_B = z_B, t = t_fine)))
}

calc_composite_cost_matrix <- function(wt_centers, mut_centers, time_points) {
    n_wt <- nrow(wt_centers)
    n_mut <- nrow(mut_centers)
    cost_matrix <- matrix(0, n_wt, n_mut)
    shape_dist_matrix <- matrix(0, n_wt, n_mut)
    amp_dist_matrix <- matrix(0, n_wt, n_mut)
    phase_dist_matrix <- matrix(0, n_wt, n_mut)
    pearson_r_matrix <- matrix(0, n_wt, n_mut)
    deriv_r_matrix <- matrix(0, n_wt, n_mut)
    for (i in 1:n_wt) {
        for (j in 1:n_mut) {
            metrics <- calc_ddtw_metrics(center_A = wt_centers[i, ], center_B = mut_centers[j, ], t = time_points)
            cost_matrix[i, j] <- metrics$cost
            shape_dist_matrix[i, j] <- metrics$shape_dist
            amp_dist_matrix[i, j] <- metrics$amp_dist
            phase_dist_matrix[i, j] <- metrics$phase_dist
            pearson_r_matrix[i, j] <- metrics$pearson_r
            deriv_r_matrix[i, j] <- metrics$deriv_r
        }
    }
    rownames(cost_matrix) <- paste0("WT_C", 1:n_wt)
    colnames(cost_matrix) <- paste0("MUT_C", 1:n_mut)
    dimnames(shape_dist_matrix) <- dimnames(cost_matrix)
    dimnames(amp_dist_matrix) <- dimnames(cost_matrix)
    dimnames(phase_dist_matrix) <- dimnames(cost_matrix)
    dimnames(pearson_r_matrix) <- dimnames(cost_matrix)
    dimnames(deriv_r_matrix) <- dimnames(cost_matrix)
    return(list(cost_matrix = cost_matrix, shape_dist_matrix = shape_dist_matrix, amp_dist_matrix = amp_dist_matrix, 
        phase_dist_matrix = phase_dist_matrix, pearson_r_matrix = pearson_r_matrix, deriv_r_matrix = deriv_r_matrix, 
        weights = list(w_shape = COST_PARAMS$w_shape, w_amp = COST_PARAMS$w_amp, w_phase = COST_PARAMS$w_phase)))
}

estimate_m_sj <- function(N, D, m_lower = 1.25, m_upper = 2, verbose = TRUE) {
    term1 <- (1418/N + 22.05) * D^(-2)
    term2 <- (12.33/N + 0.243) * D^(-0.0406 * log(N))
    term3 <- -0.1134
    m_raw <- 1 + term1 + term2 + term3
    m_constrained <- max(min(m_raw, m_upper), m_lower)
    truncated <- m_raw < m_lower || m_raw > m_upper
    if (verbose) {
        cat(sprintf("  Schw<U+00E4>mmle-Jensen<U+539F><U+59CB><U+8BA1><U+7B97>: m = %.4f\n", m_raw))
        if (truncated) {
            cat(sprintf("  ! <U+539F><U+59CB>m=%.4f<U+8D85><U+51FA><U+7EA6><U+675F><U+533A><U+95F4>[%.2f, %.2f]<U+FF0C><U+622A><U+65AD><U+81F3>m=%.4f\n", 
                m_raw, m_lower, m_upper, m_constrained))
        }
        else {
            cat(sprintf("  <U+2714> m=%.4f <U+5728><U+7EA6><U+675F><U+533A><U+95F4>[%.2f, %.2f]<U+5185>\n", 
                m_constrained, m_lower, m_upper))
        }
    }
    return(list(m = m_constrained, m_raw = m_raw, N = N, D = D, truncated = truncated, bounds = c(lower = m_lower, 
        upper = m_upper)))
}

calc_xie_beni <- function(data, centers, membership, m) {
    N <- nrow(data)
    c <- nrow(centers)
    compactness <- 0
    for (i in 1:c) {
        for (j in 1:N) {
            dist_sq <- sum((data[j, ] - centers[i, ])^2)
            compactness <- compactness + (membership[j, i]^m) * dist_sq
        }
    }
    if (c < 2) 
        return(Inf)
    min_center_dist_sq <- Inf
    for (i in 1:(c - 1)) {
        for (k in (i + 1):c) {
            dist_sq <- sum((centers[i, ] - centers[k, ])^2)
            if (dist_sq < min_center_dist_sq) {
                min_center_dist_sq <- dist_sq
            }
        }
    }
    if (min_center_dist_sq == 0) 
        return(Inf)
    separation <- N * min_center_dist_sq
    xb <- compactness/separation
    return(xb)
}

calc_kwon_index <- function(data, centers, membership, m) {
    N <- nrow(data)
    c <- nrow(centers)
    compactness <- 0
    for (i in 1:c) {
        for (j in 1:N) {
            dist_sq <- sum((data[j, ] - centers[i, ])^2)
            compactness <- compactness + (membership[j, i]^m) * dist_sq
        }
    }
    global_center <- colMeans(centers)
    penalty <- sum(apply(centers, 1, function(v) sum((v - global_center)^2)))/c
    if (c < 2) 
        return(Inf)
    min_center_dist_sq <- Inf
    for (i in 1:(c - 1)) {
        for (k in (i + 1):c) {
            dist_sq <- sum((centers[i, ] - centers[k, ])^2)
            if (dist_sq < min_center_dist_sq) {
                min_center_dist_sq <- dist_sq
            }
        }
    }
    if (min_center_dist_sq == 0) 
        return(Inf)
    kwon <- (compactness + penalty)/min_center_dist_sq
    return(kwon)
}

apply_sample_size_constraint <- function(c_range, N, pipeline_type = "global") {
    c_max_sqrt <- floor(sqrt(N))
    c_max_ratio <- floor(N/10)
    if (pipeline_type == "subcluster") {
        if (N < 50) {
            c_max_theoretical <- min(4, c_max_sqrt, c_max_ratio)
        }
        else if (N < 100) {
            c_max_theoretical <- min(floor(sqrt(N)/1.5), c_max_ratio, 6)
        }
        else {
            c_max_theoretical <- min(c_max_sqrt, c_max_ratio)
        }
    }
    else {
        c_max_theoretical <- min(c_max_sqrt, c_max_ratio)
    }
    c_min_user <- min(c_range)
    c_max_constrained <- max(c_max_theoretical, c_min_user + 2)
    c_range_constrained <- c_range[c_range <= c_max_constrained]
    if (length(c_range_constrained) < 3) {
        c_range_constrained <- c_min_user:min(c_min_user + 2, max(c_range))
        warning(sprintf("<U+6837><U+672C><U+91CF>N=%d<U+8FC7><U+5C0F><U+FF0C>c_range<U+88AB><U+7EA6><U+675F><U+4E3A>[%d, %d]", 
            N, min(c_range_constrained), max(c_range_constrained)))
    }
    return(list(c_range = c_range_constrained, c_max_theoretical = c_max_theoretical, c_max_sqrt = c_max_sqrt, 
        c_max_ratio = c_max_ratio, was_constrained = max(c_range) > c_max_constrained))
}

calc_discrete_curvature <- function(y) {
    n <- length(y)
    if (n < 3) 
        return(rep(0, n))
    curvature <- rep(0, n)
    for (i in 2:(n - 1)) {
        d1 <- y[i] - y[i - 1]
        d2 <- y[i + 1] - y[i]
        y_prime <- (d1 + d2)/2
        y_double_prime <- d2 - d1
        curvature[i] <- abs(y_double_prime)/(1 + y_prime^2)^1.5
    }
    return(curvature)
}

find_valleys_with_prominence <- function(x) {
    n <- length(x)
    data_range <- max(x) - min(x)
    if (data_range == 0) 
        data_range <- 1
    valley_indices <- c()
    for (i in 2:(n - 1)) {
        if (x[i] < x[i - 1] && x[i] <= x[i + 1]) {
            valley_indices <- c(valley_indices, i)
        }
    }
    prominences <- numeric(length(valley_indices))
    for (j in seq_along(valley_indices)) {
        valley_idx <- valley_indices[j]
        valley_val <- x[valley_idx]
        left_max <- valley_val
        if (valley_idx > 1) {
            for (i in (valley_idx - 1):1) {
                if (x[i] < valley_val) 
                  break
                left_max <- max(left_max, x[i])
            }
        }
        right_max <- valley_val
        if (valley_idx < n) {
            for (i in (valley_idx + 1):n) {
                if (x[i] < valley_val) 
                  break
                right_max <- max(right_max, x[i])
            }
        }
        base <- min(left_max, right_max)
        prominences[j] <- base - valley_val
    }
    rel_prominences <- prominences/data_range
    return(list(valley_indices = valley_indices, prominences = prominences, rel_prominences = rel_prominences, 
        data_range = data_range))
}

classify_curve_morphology <- function(values, c_values, prominence_threshold = 0.1) {
    n <- length(values)
    valley_info <- find_valleys_with_prominence(values)
    first_third_idx <- 1:max(2, n%/%3)
    last_third_idx <- max(1, n - n%/%3 + 1):n
    middle_idx <- max(2, n%/%4):min(n - 1, 3 * n%/%4)
    first_third_mean <- mean(values[first_third_idx])
    last_third_mean <- mean(values[last_third_idx])
    middle_min <- min(values[middle_idx])
    middle_mean <- mean(values[middle_idx])
    is_u_shaped <- (first_third_mean > middle_min * 1.05) && (last_third_mean > middle_min * 1.05)
    has_significant_valley <- length(valley_info$valley_indices) > 0 && max(valley_info$rel_prominences, na.rm = TRUE) >= 
        prominence_threshold
    n_decreasing <- sum(diff(values) < 0)
    monotonicity_ratio <- n_decreasing/(n - 1)
    is_strongly_monotonic <- monotonicity_ratio > 0.85
    if (is_u_shaped || has_significant_valley) {
        reason_parts <- c()
        if (is_u_shaped) 
            reason_parts <- c(reason_parts, "U_shape_detected")
        if (has_significant_valley) {
            max_prom <- max(valley_info$rel_prominences, na.rm = TRUE)
            reason_parts <- c(reason_parts, sprintf("significant_valley(%.1f%%)", max_prom * 100))
        }
        return(list(curve_type = "U_SHAPED_OR_VALLEY", reason = paste(reason_parts, collapse = " + "), strategy = "select_global_minimum", 
            is_u_shaped = is_u_shaped, has_significant_valley = has_significant_valley, max_rel_prominence = ifelse(length(valley_info$rel_prominences) > 
                0, max(valley_info$rel_prominences), 0), valley_info = valley_info, monotonicity_ratio = monotonicity_ratio))
    }
    else if (is_strongly_monotonic) {
        return(list(curve_type = "MONOTONIC_DECREASING", reason = sprintf("monotonicity=%.1f%%", monotonicity_ratio * 
            100), strategy = "max_curvature_or_elbow", is_u_shaped = FALSE, has_significant_valley = FALSE, 
            max_rel_prominence = ifelse(length(valley_info$rel_prominences) > 0, max(valley_info$rel_prominences), 
                0), valley_info = valley_info, monotonicity_ratio = monotonicity_ratio))
    }
    else {
        return(list(curve_type = "FLUCTUATING", reason = sprintf("no_clear_pattern(monotonicity=%.1f%%, max_prom=%.1f%%)", 
            monotonicity_ratio * 100, ifelse(length(valley_info$rel_prominences) > 0, max(valley_info$rel_prominences) * 
                100, 0)), strategy = "smooth_then_select", is_u_shaped = FALSE, has_significant_valley = FALSE, 
            max_rel_prominence = ifelse(length(valley_info$rel_prominences) > 0, max(valley_info$rel_prominences), 
                0), valley_info = valley_info, monotonicity_ratio = monotonicity_ratio))
    }
}

classify_xb_curve_shape <- function(xb_values, threshold = 0.03) {
    result <- classify_curve_morphology(xb_values, seq_along(xb_values), threshold)
    if (result$curve_type == "U_SHAPED_OR_VALLEY") {
        return(list(curve_type = "NON_CONVEX", reason = result$reason, max_rel_prominence = result$max_rel_prominence, 
            valley_info = result$valley_info))
    }
    else {
        return(list(curve_type = "QUASI_MONOTONIC", reason = result$reason, max_rel_prominence = result$max_rel_prominence, 
            valley_info = result$valley_info))
    }
}

pava_decreasing <- function(x) {
    n <- length(x)
    if (n <= 1) 
        return(x)
    y <- -x
    result <- y
    i <- 1
    while (i < n) {
        if (result[i] > result[i + 1]) {
            j <- i + 1
            pool_sum <- result[i] + result[j]
            pool_count <- 2
            while (j < n && (pool_sum/pool_count) > result[j + 1]) {
                j <- j + 1
                pool_sum <- pool_sum + result[j]
                pool_count <- pool_count + 1
            }
            pool_mean <- pool_sum/pool_count
            for (k in i:j) {
                result[k] <- pool_mean
            }
            while (i > 1 && result[i - 1] > result[i]) {
                i_start <- i - 1
                while (i_start > 1 && result[i_start - 1] == result[i_start]) {
                  i_start <- i_start - 1
                }
                pool_sum <- sum(result[i_start:j])
                pool_count <- j - i_start + 1
                pool_mean <- pool_sum/pool_count
                for (k in i_start:j) {
                  result[k] <- pool_mean
                }
                i <- i_start
            }
            i <- j + 1
        }
        else {
            i <- i + 1
        }
    }
    return(-result)
}

kneedle_detect <- function(x, y, S = 1) {
    n <- length(x)
    if (n < 3) {
        return(list(knee_idx = 1, knee_x = x[1], knee_y = y[1], differences = rep(0, n), at_boundary = TRUE))
    }
    x_range <- max(x) - min(x)
    y_range <- max(y) - min(y)
    if (x_range == 0) 
        x_range <- 1
    if (y_range == 0) 
        y_range <- 1
    x_norm <- (x - min(x))/x_range
    y_norm <- (y - min(y))/y_range
    differences <- y_norm + x_norm - 1
    abs_diff <- abs(differences)
    interior_indices <- 2:(n - 1)
    if (length(interior_indices) == 0) 
        interior_indices <- 1:n
    knee_idx <- interior_indices[which.max(abs_diff[interior_indices])]
    at_boundary <- (knee_idx == 1 || knee_idx == n)
    return(list(knee_idx = knee_idx, knee_x = x[knee_idx], knee_y = y[knee_idx], differences = differences, 
        at_boundary = at_boundary))
}

find_optimal_c_xb_minimum <- function(c_values, xb_values) {
    n <- length(c_values)
    valley_indices <- c()
    for (i in 2:(n - 1)) {
        if (xb_values[i] < xb_values[i - 1] && xb_values[i] <= xb_values[i + 1]) {
            valley_indices <- c(valley_indices, i)
        }
    }
    if (length(valley_indices) > 0) {
        candidate_xbs <- xb_values[valley_indices]
        best_valley_idx <- valley_indices[which.min(candidate_xbs)]
        optimal_idx <- best_valley_idx
        selection_method <- "valley_xb_minimum"
    }
    else {
        interior_indices <- 2:(n - 1)
        if (length(interior_indices) > 0) {
            optimal_idx <- interior_indices[which.min(xb_values[interior_indices])]
            selection_method <- "interior_xb_minimum"
        }
        else {
            optimal_idx <- which.min(xb_values)
            selection_method <- "global_xb_minimum"
        }
    }
    optimal_c <- c_values[optimal_idx]
    at_boundary <- (optimal_idx == 1 || optimal_idx == n)
    return(list(optimal_c = optimal_c, optimal_idx = optimal_idx, optimal_xb = xb_values[optimal_idx], at_boundary = isTRUE(at_boundary), 
        valley_indices = valley_indices, selection_method = selection_method))
}

find_optimal_c_kneedle_xb <- function(c_values, xb_values, S = 1) {
    xb_smoothed <- pava_decreasing(xb_values)
    kneedle_result <- kneedle_detect(c_values, xb_smoothed, S = S)
    optimal_c <- kneedle_result$knee_x
    optimal_idx <- kneedle_result$knee_idx
    at_boundary <- isTRUE(kneedle_result$at_boundary)
    return(list(optimal_c = optimal_c, optimal_idx = optimal_idx, optimal_xb = xb_smoothed[optimal_idx], xb_smoothed = xb_smoothed, 
        kneedle_result = kneedle_result, at_boundary = at_boundary, selection_method = "pava_kneedle"))
}

find_optimal_c_xb_based <- function(c_values, xb_values, prominence_threshold = 0.03, kneedle_S = 1) {
    curve_class <- classify_xb_curve_shape(xb_values, threshold = prominence_threshold)
    if (curve_class$curve_type == "NON_CONVEX") {
        selection_result <- find_optimal_c_xb_minimum(c_values, xb_values)
        selection_result$curve_class <- curve_class
        selection_result$strategy <- "NON_CONVEX -> valley_xb_minimum"
    }
    else {
        selection_result <- find_optimal_c_kneedle_xb(c_values, xb_values, S = kneedle_S)
        selection_result$curve_class <- curve_class
        selection_result$strategy <- "QUASI_MONOTONIC -> pava_kneedle"
    }
    return(selection_result)
}

find_optimal_c_unified <- function(eset, c_range, m, pipeline_type = "global", prominence_threshold = NULL, smoothing_span = NULL) {
    # Matrix-only adapter; unchanged numerical algorithm and input values.
    data_matrix <- as.matrix(eset)
    N <- nrow(data_matrix)
    D <- ncol(data_matrix)
    if (is.null(prominence_threshold)) {
        prominence_threshold <- ifelse(pipeline_type == "subcluster", 0.15, 0.1)
    }
    if (is.null(smoothing_span)) {
        smoothing_span <- ifelse(pipeline_type == "subcluster", 0.5, 0.3)
    }
    constraint_result <- apply_sample_size_constraint(c_range, N, pipeline_type)
    c_range_constrained <- constraint_result$c_range
    cat(sprintf("  [Sample Constraint] N=%d, sqrt(N)=%.1f, c_max_theoretical=%d\n", N, sqrt(N), constraint_result$c_max_theoretical))
    if (constraint_result$was_constrained) {
        cat(sprintf("    Original c_range=[%d,%d] -> Constrained=[%d,%d]\n", min(c_range), max(c_range), min(c_range_constrained), 
            max(c_range_constrained)))
    }
    kwon_values <- numeric(length(c_range_constrained))
    xb_values <- numeric(length(c_range_constrained))
    empty_cluster_detected <- FALSE
    cat(sprintf("\n  [Index Scan] c in [%d, %d]\n", min(c_range_constrained), max(c_range_constrained)))
    for (i in seq_along(c_range_constrained)) {
        c_val <- c_range_constrained[i]
        set.seed(ALGORITHM_SEED)
        cl <- e1071::cmeans(data_matrix, centers = c_val, method = "cmeans", m = m, iter.max = 1000)
        if (cl$iter >= 1000) stop("Unconverged c scan candidate: ", c_val)
        max_memberships <- apply(cl$membership, 2, max)
        if (any(max_memberships < MEMBERSHIP_CUTOFF)) {
            cat(sprintf("    c=%2d: Warning - Empty cluster detected, stopping scan\n", c_val))
            empty_cluster_detected <- TRUE
            if (i == 1L) stop("The first candidate already has a cluster without core members. Review c_range, m and membership cutoff; no zero-valued diagnostic is accepted.", call. = FALSE)
            if (i > 1) {
                c_range_constrained <- c_range_constrained[1:(i - 1)]
                kwon_values <- kwon_values[1:(i - 1)]
                xb_values <- xb_values[1:(i - 1)]
            }
            break
        }
        kwon_values[i] <- calc_kwon_index(data_matrix, cl$centers, cl$membership, m)
        xb_values[i] <- calc_xie_beni(data_matrix, cl$centers, cl$membership, m)
        cat(sprintf("    c=%2d: Kwon=%.4f, XB=%.6f\n", c_val, kwon_values[i], xb_values[i]))
    }
    if (length(c_range_constrained) < 3) {
        warning("c_range too small for curve analysis, returning midpoint")
        mid_idx <- ceiling(length(c_range_constrained)/2)
        return(list(optimal_c = c_range_constrained[mid_idx], optimal_idx = mid_idx, optimal_kwon = kwon_values[mid_idx], 
            kwon_values = kwon_values, xb_values = xb_values, c_range = c_range_constrained, curve_class = list(curve_type = "INSUFFICIENT_DATA", 
                reason = "too_few_points"), selection_method = "fallback_midpoint", at_boundary = FALSE, N = N, 
            D = D, empty_cluster_detected = empty_cluster_detected))
    }
    curve_class <- classify_curve_morphology(kwon_values, c_range_constrained, prominence_threshold)
    cat(sprintf("\n  [Curve Classification] %s\n", curve_class$curve_type))
    cat(sprintf("    Reason: %s\n", curve_class$reason))
    cat(sprintf("    Strategy: %s\n", curve_class$strategy))
    if (curve_class$curve_type == "U_SHAPED_OR_VALLEY") {
        optimal_idx <- which.min(kwon_values)
        selection_method <- "global_kwon_minimum"
    }
    else if (curve_class$curve_type == "MONOTONIC_DECREASING") {
        curvature <- calc_discrete_curvature(kwon_values)
        interior_indices <- 2:(length(kwon_values) - 1)
        if (length(interior_indices) > 0) {
            interior_curvatures <- curvature[interior_indices]
            max_curv_interior_idx <- which.max(interior_curvatures)
            optimal_idx <- interior_indices[max_curv_interior_idx]
            selection_method <- "max_curvature"
            if (max(curvature, na.rm = TRUE) < 0.01) {
                optimal_idx <- max(2, ceiling(length(c_range_constrained)/3))
                selection_method <- "conservative_fallback_one_third"
                cat(sprintf("    Warning: Curvature peak not prominent, using conservative strategy\n"))
            }
        }
        else {
            optimal_idx <- 1
            selection_method <- "fallback_first"
        }
    }
    else {
        if (length(kwon_values) >= 4) {
            kwon_smoothed <- lowess(c_range_constrained, kwon_values, f = smoothing_span)$y
            optimal_idx <- which.min(kwon_smoothed)
            selection_method <- "smoothed_minimum"
        }
        else {
            optimal_idx <- which.min(kwon_values)
            selection_method <- "global_kwon_minimum_fallback"
        }
    }
    optimal_c <- c_range_constrained[optimal_idx]
    at_boundary <- (optimal_idx == 1 || optimal_idx == length(c_range_constrained))
    prominence_valid <- NA
    if (curve_class$curve_type == "U_SHAPED_OR_VALLEY") {
        valley_info <- curve_class$valley_info
        if (!is.null(valley_info) && optimal_idx %in% valley_info$valley_indices) {
            prom_idx <- which(valley_info$valley_indices == optimal_idx)
            prominence_valid <- valley_info$rel_prominences[prom_idx] >= prominence_threshold
        }
    }
    cat(sprintf("\n  [Selection Result] c*=%d (Kwon=%.4f, XB=%.6f) [%s]\n", optimal_c, kwon_values[optimal_idx], 
        xb_values[optimal_idx], selection_method))
    if (at_boundary) {
        cat("    Warning: Optimal c at boundary, consider adjusting c_range\n")
    }
    return(list(optimal_c = optimal_c, optimal_idx = optimal_idx, optimal_kwon = kwon_values[optimal_idx], 
        optimal_xb = xb_values[optimal_idx], kwon_values = kwon_values, xb_values = xb_values, c_range = c_range_constrained, 
        curve_class = curve_class, selection_method = selection_method, at_boundary = at_boundary, prominence_valid = prominence_valid, 
        N = N, D = D, empty_cluster_detected = empty_cluster_detected, constraint_result = constraint_result))
}

solve_asymmetric_LSAP <- function(cost_matrix) {
    n_wt <- nrow(cost_matrix)
    n_mut <- ncol(cost_matrix)
    if (n_wt <= n_mut) {
        cat(sprintf("  <U+6267><U+884C><U+6B63><U+5411><U+5339><U+914D> (N_WT=%d <= N_MUT=%d)\n", n_wt, n_mut))
        solution <- clue::solve_LSAP(cost_matrix, maximum = FALSE)
        optimal_matching <- as.integer(solution)
        matching_type <- "forward"
        unmatched_mut <- setdiff(1:n_mut, optimal_matching)
        result <- list(matching = optimal_matching, matching_type = matching_type, n_matched = n_wt, unmatched_wt = integer(0), 
            unmatched_mut = unmatched_mut, base_condition = "WT")
    }
    else {
        cat(sprintf("  <U+6267><U+884C><U+8F6C><U+7F6E><U+5339><U+914D> (N_WT=%d > N_MUT=%d)\n", n_wt, n_mut))
        transposed_matrix <- t(cost_matrix)
        solution <- clue::solve_LSAP(transposed_matrix, maximum = FALSE)
        mut_to_wt_matching <- as.integer(solution)
        optimal_matching <- rep(NA_integer_, n_wt)
        for (j in 1:n_mut) {
            wt_idx <- mut_to_wt_matching[j]
            optimal_matching[wt_idx] <- j
        }
        matching_type <- "transposed"
        unmatched_wt <- which(is.na(optimal_matching))
        result <- list(matching = optimal_matching, matching_type = matching_type, n_matched = n_mut, unmatched_wt = unmatched_wt, 
            unmatched_mut = integer(0), base_condition = "MUT")
    }
    return(result)
}

classify_regulation_status_v10 <- function(shape_dist, amp_dist, phase_dist, range_wt, range_mut) {
    shape_changed <- shape_dist > CLASSIFY_THRESHOLDS$shape
    amp_changed <- amp_dist > CLASSIFY_THRESHOLDS$amp
    phase_changed <- phase_dist > CLASSIFY_THRESHOLDS$phase
    if (!shape_changed && !amp_changed && !phase_changed) {
        return("Conserved")
    }
    if (shape_changed) {
        return("Shape_Altered")
    }
    if (amp_changed) {
        if (range_mut < range_wt) {
            return("Amplitude_Repressed")
        }
        else {
            return("Amplitude_Enhanced")
        }
    }
    if (phase_changed) {
        return("Phase_Shifted")
    }
    return("Conserved")
}

assess_cluster_morphology <- function(center_wt, center_mut, t) {
    metrics <- calc_ddtw_metrics(center_wt, center_mut, t)
    regulation_status <- classify_regulation_status_v10(metrics$shape_dist, metrics$amp_dist, metrics$phase_dist, 
        metrics$range_A, metrics$range_B)
    return(list(cost = metrics$cost, shape_dist = metrics$shape_dist, amp_dist = metrics$amp_dist, phase_dist = metrics$phase_dist, 
        ddtw_distance = metrics$ddtw_distance, pearson_r = metrics$pearson_r, deriv_r = metrics$deriv_r, range_wt = metrics$range_A, 
        range_mut = metrics$range_B, regulation_status = regulation_status, dtw_path = metrics$dtw_path))
}

classify_fate_hierarchical <- function(shape_dist, amp_dist, phase_dist, shape_threshold = CLASSIFY_THRESHOLDS$shape, 
    amp_threshold = CLASSIFY_THRESHOLDS$amp, phase_threshold = CLASSIFY_THRESHOLDS$phase) {
    if (shape_dist > shape_threshold) {
        return("Shape_Diverged")
    }
    if (amp_dist > amp_threshold) {
        return("Amp_Altered")
    }
    if (phase_dist > phase_threshold) {
        return("Phase_Shifted")
    }
    return("Conserved")
}

calc_raw_fate_metrics <- function(wt_center, sub_center, t) {
    metrics <- calc_ddtw_metrics(wt_center, sub_center, t)
    return(list(shape_dist = metrics$shape_dist, amp_dist = metrics$amp_dist, phase_dist = metrics$phase_dist, 
        ddtw_distance = metrics$ddtw_distance, pearson_r = metrics$pearson_r, deriv_r = metrics$deriv_r, range_wt = metrics$range_A, 
        range_sub = metrics$range_B))
}

get_priority_category <- function(shape_dist, amp_dist, phase_dist) {
    if (shape_dist > CLASSIFY_THRESHOLDS$shape) 
        return("Shape")
    if (amp_dist > CLASSIFY_THRESHOLDS$amp) 
        return("Amp")
    if (phase_dist > CLASSIFY_THRESHOLDS$phase) 
        return("Phase")
    return("Conserved")
}

get_priority_order <- function(category) {
    priority_map <- c(Conserved = 1, Shape = 2, Amp = 3, Phase = 4)
    order_val <- priority_map[category]
    if (is.na(order_val)) 
        order_val <- 5
    return(order_val)
}

