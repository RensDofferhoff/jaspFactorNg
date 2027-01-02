# Native theme-free Vega-Lite v6 plot builders for `jaspFactorNg` (zero hardcoded theme fonts/colors).
# - `jg_scree_plot()` for NoF / PCA / EFA scree plots
# - Native SEM circle/rectangle Vega-Lite v6 path diagrams for PCA / EFA / CFA
# - `jg_heatmap()` for CFA misfit heatmaps

.plot_scree <- function(real_eigs, sim_eigs = NULL, sim_label = NULL,
                        threshold = 1.0, x_label = "Component",
                        width = 480L, height = 320L) {
  p <- length(real_eigs)
  if (p < 1L) return(NULL)
  sim <- if (!is.null(sim_eigs) && length(sim_eigs) == p) as.numeric(sim_eigs) else NULL
  thr <- if (!is.null(threshold) && is.finite(threshold)) as.numeric(threshold) else NULL
  jaspGraphsNg::jg_scree_plot(
    eigenvalues           = as.numeric(real_eigs),
    simulated_eigenvalues = sim,
    kaiser_threshold      = thr,
    component_label       = x_label,
    y_label               = "Eigenvalue",
    data_label            = "Data",
    sim_label             = sim_label %||% "Simulated data (95th percentile)",
    width                 = as.integer(width),
    height                = as.integer(height)
  )
}

.emit_scree_plot <- function(report, real_eigs, sim_eigs, thr_key, include_pa,
                             threshold, x_label, opts) {
  sim_lbl <- if (identical(thr_key, "mean")) "Simulated data (mean)" else "Simulated data (95th percentile)"
  spec <- .plot_scree(
    real_eigs = real_eigs,
    sim_eigs  = if (isTRUE(include_pa)) sim_eigs else NULL,
    sim_label = sim_lbl,
    threshold = threshold,
    x_label   = x_label,
    width     = opts$plot_width,
    height    = opts$plot_height
  )
  if (!is.null(spec)) {
    report$plot("plots/scree", "Scree Plot", spec, width = opts$plot_width, height = opts$plot_height)
  }
  invisible(spec)
}

.trunc_lbl <- function(s, max_ch = 16L) {
  s <- as.character(s)
  ifelse(nchar(s) > max_ch, paste0(substr(s, 1L, max_ch - 1L), "\u2026"), s)
}

.path_spread <- function(k, lo, hi) {
  if (k == 1L) 0.5 * (lo + hi) else seq(hi, lo, length.out = k)
}

.path_build_cor_arcs <- function(factor_cor, fac_x, fac_y, factor_labels, rotated) {
  n_fac <- length(fac_x)
  if (is.null(factor_cor) || n_fac < 2L || !is.matrix(factor_cor)) {
    return(list(arc_df = NULL, lbl_df = NULL))
  }
  arc_parts <- list()
  arc_lbls <- list()
  t_seq <- seq(0, 1, length.out = 21L)
  mid_idx <- 11L
  for (a in seq_len(n_fac - 1L)) {
    for (b in (a + 1L):n_fac) {
      cv <- as.numeric(factor_cor[a, b])
      if (!is.finite(cv) || abs(cv) < 1e-6) next
      span <- b - a
      if (isTRUE(rotated)) {
        bulge <- 1.50 + 2.75 * (span - 1)
        p0x <- fac_x[a] - 0.50; p0y <- fac_y[a] - 0.16
        p2x <- fac_x[b] - 0.50; p2y <- fac_y[b] + 0.16
        cx  <- min(p0x, p2x) - bulge; cy <- 0.5 * (p0y + p2y)
      } else {
        bulge <- 1.80 + 2.60 * (span - 1)
        p0x <- fac_x[a] + 0.16; p0y <- fac_y[a] + 0.58
        p2x <- fac_x[b] - 0.16; p2y <- fac_y[b] + 0.58
        cx  <- 0.5 * (p0x + p2x); cy <- max(p0y, p2y) + bulge
      }
      bx <- (1 - t_seq)^2 * p0x + 2 * (1 - t_seq) * t_seq * cx + t_seq^2 * p2x
      by <- (1 - t_seq)^2 * p0y + 2 * (1 - t_seq) * t_seq * cy + t_seq^2 * p2y
      arc_parts[[length(arc_parts) + 1L]] <- data.frame(
        arc_id = rep(sprintf("cor_%d_%d", a, b), length(t_seq)),
        step = seq_along(t_seq), x = bx, y = by, cor = rep(cv, length(t_seq)),
        pair = rep(paste(factor_labels[a], "\u2194", factor_labels[b]), length(t_seq)),
        stringsAsFactors = FALSE
      )
      arc_lbls[[length(arc_lbls) + 1L]] <- data.frame(
        x = bx[mid_idx], y = by[mid_idx], lbl = sprintf("%.2f", cv), stringsAsFactors = FALSE
      )
    }
  }
  if (length(arc_parts) == 0L) return(list(arc_df = NULL, lbl_df = NULL))
  list(arc_df = do.call(rbind, arc_parts), lbl_df = do.call(rbind, arc_lbls))
}

.path_stub_layers <- function(x, y, x2, y2, tx, ty, vals, align, x_ch, y_ch,
                              show_params, font_size, baseline = "middle") {
  ok <- is.finite(vals)
  if (!any(ok)) return(list())
  df <- data.frame(
    x = x[ok], x2 = x2[ok], y = y[ok], y2 = y2[ok],
    tx = tx[ok], ty = ty[ok], lbl = sprintf("%.2f", vals[ok]),
    stringsAsFactors = FALSE
  )
  out <- list(
    jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(3, 2), strokeWidth = 1.2, opacity = 0.7, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_ch("x"), y = y_ch("y"), x2 = jaspGraphsNg::vl_field("x2"), y2 = jaspGraphsNg::vl_field("y2"))
  )
  if (isTRUE(show_params)) {
    out[[2L]] <- jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_text(fontSize = max(8, as.numeric(font_size) - 1), align = align, baseline = baseline, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_ch("tx"), y = y_ch("ty"), text = jaspGraphsNg::vl_text("lbl"))
  }
  out
}

.plot_path_diagram <- function(loadings_mat,
                               factor_labels,
                               indicator_labels,
                               factor_cor = NULL,
                               resid_var = NULL,
                               latent_var = NULL,
                               second_order = NULL,
                               intercepts = NULL,
                               latent_means = NULL,
                               cutoff = 0.0,
                               show_params = TRUE,
                               show_variances = TRUE,
                               show_means = FALSE,
                               rotated = TRUE,
                               font_size = 10,
                               reorder_indicators = TRUE,
                               cor_is_cov = FALSE,
                               width = 560L,
                               height = NULL) {
  L <- as.matrix(loadings_mat)
  n_ind <- nrow(L)
  n_fac <- ncol(L)
  if (n_ind < 1L || n_fac < 1L) return(NULL)

  factor_labels <- vapply(as.character(factor_labels), jaspNg::jasp_decode, character(1L), USE.NAMES = FALSE)
  indicator_labels <- vapply(as.character(indicator_labels), jaspNg::jasp_decode, character(1L), USE.NAMES = FALSE)

  if (isTRUE(reorder_indicators) && n_fac > 1L) {
    ord <- order(apply(abs(L), 1L, which.max))
    L <- L[ord, , drop = FALSE]
    indicator_labels <- indicator_labels[ord]
    if (!is.null(resid_var)) resid_var <- resid_var[ord]
    if (!is.null(intercepts)) intercepts <- intercepts[ord]
  }

  has_so <- !is.null(second_order) && length(second_order$weights) > 0L
  has_any_arcs <- FALSE
  if (!is.null(factor_cor) && n_fac >= 2L && is.matrix(factor_cor)) {
    ut <- factor_cor[upper.tri(factor_cor)]
    has_any_arcs <- any(is.finite(ut) & abs(ut) >= 1e-6)
  }

  if (is.null(height)) {
    height <- if (isTRUE(rotated)) max(300L, 48L * max(n_ind, n_fac) + 70L) else if (has_so) 460L else 360L
  }

  if (isTRUE(rotated)) {
    fac_x <- rep(if (has_so) 3.8 else if (has_any_arcs) 3.2 else 2.4, n_fac)
    fac_y <- .path_spread(n_fac, 1.5, 8.5)
    ind_x <- rep(if (has_so) 8.2 else 7.8, n_ind)
    ind_y <- .path_spread(n_ind, 0.8, 9.2)
    so_x  <- if (has_so) 1.0 else numeric(0)
    so_y  <- if (has_so) 5.0 else numeric(0)
  } else {
    fac_x <- .path_spread(n_fac, 8.2, 1.8)
    fac_y <- rep(if (has_so) 5.4 else 6.6, n_fac)
    ind_x <- .path_spread(n_ind, 9.1, 0.9)
    ind_y <- rep(2.2, n_ind)
    so_x  <- if (has_so) 5.0 else numeric(0)
    so_y  <- if (has_so) 8.6 else numeric(0)
  }

  ind_step <- if (isTRUE(rotated)) (9.2 - 0.8) / max(n_ind - 1, 1) else (9.1 - 0.9) / max(n_ind - 1, 1)
  bw <- if (isTRUE(rotated)) 0.85 else min(0.42, 0.42 * ind_step)
  bh <- if (isTRUE(rotated)) min(0.34, 0.38 * ind_step) else 0.42
  so_lbl <- if (has_so) jaspNg::jasp_decode(as.character(second_order$label %||% "Second-Order")[1L]) else character(0)

  # Directed loading edges (backed off from circle/rectangle boundaries)
  e_rows <- list()
  for (j in seq_len(n_fac)) {
    for (i in seq_len(n_ind)) {
      w <- as.numeric(L[i, j])
      if (!is.finite(w) || abs(w) < cutoff) next
      x0 <- fac_x[j]; y0 <- fac_y[j]
      x1 <- ind_x[i]; y1 <- ind_y[i]
      dx <- x1 - x0; dy <- y1 - y0
      dist <- sqrt(dx^2 + dy^2)
      if (dist > 1e-6) {
        ux <- dx / dist; uy <- dy / dist
        xs <- x0 + ux * 0.55; ys <- y0 + uy * 0.55
        tx <- if (abs(ux) > 1e-6) (bw + 0.08) / abs(ux) else Inf
        ty <- if (abs(uy) > 1e-6) (bh + 0.08) / abs(uy) else Inf
        back_end <- min(tx, ty, dist * 0.45)
        xe <- x1 - ux * back_end; ye <- y1 - uy * back_end
      } else {
        xs <- x0; ys <- y0; xe <- x1; ye <- y1
      }
      e_rows[[length(e_rows) + 1L]] <- data.frame(
        from       = factor_labels[j],
        to         = indicator_labels[i],
        x          = xs,
        y          = ys,
        x2         = xe,
        y2         = ye,
        xm         = xs + 0.58 * (xe - xs),
        ym         = ys + 0.58 * (ye - ys),
        weight     = w,
        abs_w      = min(1.5, abs(w)),
        edge_alpha = max(0.18, min(0.92, 0.18 + 0.74 * min(1.0, abs(w)))),
        sign       = if (w >= 0) "Positive" else "Negative",
        lbl        = sprintf("%.2f", w),
        stringsAsFactors = FALSE
      )
    }
  }
  if (has_so) {
    for (k in seq_along(second_order$indices)) {
      fi <- as.integer(second_order$indices[k])
      w <- as.numeric(second_order$weights[k])
      if (!is.finite(w) || is.na(fi) || fi < 1L || fi > n_fac) next
      x0 <- so_x[1L]; y0 <- so_y[1L]
      x1 <- fac_x[fi]; y1 <- fac_y[fi]
      dx <- x1 - x0; dy <- y1 - y0
      dist <- sqrt(dx^2 + dy^2)
      ux <- if (dist > 1e-6) dx / dist else 0.0
      uy <- if (dist > 1e-6) dy / dist else 0.0
      xs <- x0 + ux * 0.55; ys <- y0 + uy * 0.55
      xe <- x1 - ux * 0.55; ye <- y1 - uy * 0.55
      e_rows[[length(e_rows) + 1L]] <- data.frame(
        from       = so_lbl[1L],
        to         = factor_labels[fi],
        x          = xs,
        y          = ys,
        x2         = xe,
        y2         = ye,
        xm         = xs + 0.5 * (xe - xs),
        ym         = ys + 0.5 * (ye - ys),
        weight     = w,
        abs_w      = min(1.5, abs(w)),
        edge_alpha = max(0.18, min(0.92, 0.18 + 0.74 * min(1.0, abs(w)))),
        sign       = if (w >= 0) "Positive" else "Negative",
        lbl        = sprintf("%.2f", w),
        stringsAsFactors = FALSE
      )
    }
  }
  edge_df <- if (length(e_rows) > 0L) do.call(rbind, e_rows) else NULL

  # Precompute factor correlation / covariance arcs so domain expands cleanly
  arcs <- .path_build_cor_arcs(factor_cor, fac_x, fac_y, factor_labels, rotated)

  x_lo <- -0.4; x_hi <- 10.6
  y_lo <- -0.4; y_hi <- 10.4
  if (!is.null(arcs$lbl_df) && nrow(arcs$lbl_df) > 0L) {
    if (isTRUE(rotated)) {
      x_lo <- min(x_lo, min(arcs$lbl_df$x) - 1.30)
    } else {
      y_hi <- max(y_hi, max(arcs$lbl_df$y) + 0.95)
    }
  }

  # Offset loading labels perpendicularly in pixel space so numbers never sit on path strokes
  if (!is.null(edge_df) && nrow(edge_df) > 0L) {
    px_per_x <- max(as.numeric(width) / max(x_hi - x_lo, 1e-6), 1.0)
    px_per_y <- max(as.numeric(height) / max(y_hi - y_lo, 1e-6), 1.0)
    dx_px <- (edge_df$x2 - edge_df$x) * px_per_x
    dy_px <- (edge_df$y2 - edge_df$y) * px_per_y
    len_px <- sqrt(dx_px^2 + dy_px^2)
    lx <- edge_df$xm
    ly <- edge_df$ym
    ok_l <- len_px > 1e-6
    if (any(ok_l)) {
      ux_p <- dx_px[ok_l] / len_px[ok_l]
      uy_p <- dy_px[ok_l] / len_px[ok_l]
      nx_p <- -uy_p
      ny_p <- ux_p
      flip <- if (isTRUE(rotated)) ny_p < 0 else nx_p < 0
      nx_p[flip] <- -nx_p[flip]
      ny_p[flip] <- -ny_p[flip]
      off_p <- 9.0 + 5.0 * abs(uy_p)
      lx[ok_l] <- lx[ok_l] + (nx_p * off_p) / px_per_x
      ly[ok_l] <- ly[ok_l] + (ny_p * off_p) / px_per_y
    }
    edge_df$lx <- lx
    edge_df$ly <- ly
  }

  sc_x <- jaspGraphsNg::vl_scale(domain = c(x_lo, x_hi), nice = FALSE, zero = FALSE)
  sc_y <- jaspGraphsNg::vl_scale(domain = c(y_lo, y_hi), nice = FALSE, zero = FALSE)
  x_ch <- function(f) jaspGraphsNg::vl_q(f, title = NULL, axis = NULL, scale = sc_x)
  y_ch <- function(f) jaspGraphsNg::vl_q(f, title = NULL, axis = NULL, scale = sc_y)

  layers <- list()

  # 1. Loading edges, endpoint dots, and parameter labels
  if (!is.null(edge_df) && nrow(edge_df) > 0L) {
    sign_enc <- jaspGraphsNg::vl_n(
      "sign", title = "Path Sign", sort = c("Positive", "Negative"),
      legend = jaspGraphsNg::vl_legend(title = "Path Sign")
    )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(edge_df) |>
      jaspGraphsNg::vl_mark_rule(clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x           = x_ch("x"),
        y           = y_ch("y"),
        x2          = jaspGraphsNg::vl_field("x2"),
        y2          = jaspGraphsNg::vl_field("y2"),
        strokeWidth = jaspGraphsNg::vl_q("abs_w", scale = jaspGraphsNg::vl_scale(domain = c(0.0, 1.5), range = c(0.8, 3.0)), legend = NULL),
        opacity     = jaspGraphsNg::vl_q("edge_alpha", scale = NULL, legend = NULL),
        color       = sign_enc,
        tooltip     = list(
          jaspGraphsNg::vl_tooltip("from:N", title = "From"),
          jaspGraphsNg::vl_tooltip("to:N", title = "To"),
          jaspGraphsNg::vl_tooltip("weight:Q", format = ".3f", title = "Loading")
        )
      )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(edge_df) |>
      jaspGraphsNg::vl_mark_point(filled = TRUE, size = 34, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = x_ch("x2"),
        y       = y_ch("y2"),
        color   = sign_enc,
        opacity = jaspGraphsNg::vl_q("edge_alpha", scale = NULL, legend = NULL)
      )
    if (isTRUE(show_params)) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(edge_df) |>
        jaspGraphsNg::vl_mark_text(
          fontSize = max(8, as.numeric(font_size) - 1),
          fontWeight = "bold",
          align = "center",
          baseline = "middle",
          clip = TRUE
        ) |>
        jaspGraphsNg::vl_encode(x = x_ch("lx"), y = y_ch("ly"), text = jaspGraphsNg::vl_text("lbl"))
    }
  }

  # 2. Factor correlation / covariance arcs + offset labels (no strike-through)
  if (!is.null(arcs$arc_df) && nrow(arcs$arc_df) > 0L) {
    cor_pair_title <- if (isTRUE(cor_is_cov)) "Covariance" else "Correlation"
    cor_val_title  <- if (isTRUE(cor_is_cov)) "Cov" else "r"
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(arcs$arc_df) |>
      jaspGraphsNg::vl_mark_line(strokeDash = c(4, 3), strokeWidth = 1.4, opacity = 0.72, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = x_ch("x"), y = y_ch("y"),
        detail = jaspGraphsNg::vl_n("arc_id"), order = jaspGraphsNg::vl_q("step"),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("pair:N", title = cor_pair_title),
          jaspGraphsNg::vl_tooltip("cor:Q", format = ".3f", title = cor_val_title)
        )
      )
    if (isTRUE(show_params) && !is.null(arcs$lbl_df) && nrow(arcs$lbl_df) > 0L) {
      arc_txt <- if (isTRUE(rotated)) {
        jaspGraphsNg::vl_chart(arcs$lbl_df) |>
          jaspGraphsNg::vl_mark_text(
            fontSize = max(8, as.numeric(font_size) - 1),
            align = "right", baseline = "middle", dx = -5, clip = TRUE
          )
      } else {
        jaspGraphsNg::vl_chart(arcs$lbl_df) |>
          jaspGraphsNg::vl_mark_text(
            fontSize = max(8, as.numeric(font_size) - 1),
            align = "center", baseline = "bottom", dy = -4, clip = TRUE
          )
      }
      layers[[length(layers) + 1L]] <- arc_txt |>
        jaspGraphsNg::vl_encode(x = x_ch("x"), y = y_ch("y"), text = jaspGraphsNg::vl_text("lbl"))
    }
  }

  # 3. Latent nodes (SEM circles with centered labels)
  lat_names <- c(factor_labels, so_lbl)
  lat_x <- c(fac_x, so_x)
  lat_y <- c(fac_y, so_y)
  lat_df <- data.frame(
    x     = lat_x,
    y     = lat_y,
    label = .trunc_lbl(lat_names, 14L),
    full  = lat_names,
    kind  = rep("Latent Factor", length(lat_names)),
    stringsAsFactors = FALSE
  )
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(lat_df) |>
    jaspGraphsNg::vl_mark_point(
      shape = "circle", size = 1800, filled = TRUE, fillOpacity = 0.12, strokeWidth = 1.8, clip = TRUE
    ) |>
    jaspGraphsNg::vl_encode(
      x = x_ch("x"), y = y_ch("y"),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("full:N", title = "Factor"),
        jaspGraphsNg::vl_tooltip("kind:N", title = "Node Type")
      )
    )
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(lat_df) |>
    jaspGraphsNg::vl_mark_text(fontSize = as.numeric(font_size), fontWeight = "bold", clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = x_ch("x"), y = y_ch("y"), text = jaspGraphsNg::vl_text("label"))

  # 4. Indicator nodes (SEM rectangles with centered labels)
  rv_num <- if (!is.null(resid_var) && length(resid_var) == n_ind) as.numeric(resid_var) else NULL
  ind_df <- data.frame(
    x     = ind_x,
    y     = ind_y,
    x_lo  = ind_x - bw,
    x_hi  = ind_x + bw,
    y_lo  = ind_y - bh,
    y_hi  = ind_y + bh,
    label = .trunc_lbl(indicator_labels, 14L),
    full  = indicator_labels,
    stringsAsFactors = FALSE
  )
  ind_tt <- list(jaspGraphsNg::vl_tooltip("full:N", title = "Indicator"))
  if (!is.null(rv_num)) {
    ind_df$resid <- ifelse(is.finite(rv_num), rv_num, NA_real_)
    ind_tt[[length(ind_tt) + 1L]] <- jaspGraphsNg::vl_tooltip("resid:Q", format = ".3f", title = "Residual / Uniqueness")
  }
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ind_df) |>
    jaspGraphsNg::vl_mark_rect(cornerRadius = 3, fillOpacity = 0.08, strokeWidth = 1.4, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = x_ch("x_lo"), x2 = jaspGraphsNg::vl_field("x_hi"),
      y = y_ch("y_lo"), y2 = jaspGraphsNg::vl_field("y_hi"),
      tooltip = ind_tt
    )
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ind_df) |>
    jaspGraphsNg::vl_mark_text(fontSize = as.numeric(font_size), clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = x_ch("x"), y = y_ch("y"), text = jaspGraphsNg::vl_text("label"))

  # 5. Residual variance stubs
  if (isTRUE(show_variances) && !is.null(rv_num)) {
    layers <- c(layers, if (isTRUE(rotated)) {
      .path_stub_layers(ind_x + bw, ind_y, ind_x + bw + 0.55, ind_y, ind_x + bw + 0.70, ind_y,
                        rv_num, "left", x_ch, y_ch, show_params, font_size)
    } else {
      .path_stub_layers(ind_x, ind_y - bh, ind_x, ind_y - bh - 0.55, ind_x, ind_y - bh - 0.75,
                        rv_num, "center", x_ch, y_ch, show_params, font_size)
    })
  }

  # 6. Latent factor variance stubs
  if (isTRUE(show_variances) && !is.null(latent_var) && length(latent_var) >= 1L) {
    n_lv <- min(length(latent_var), length(lat_x))
    lv_vals <- as.numeric(latent_var[seq_len(n_lv)])
    lx_v <- lat_x[seq_len(n_lv)]
    ly_v <- lat_y[seq_len(n_lv)]
    if (isTRUE(rotated)) {
      layers <- c(layers, .path_stub_layers(
        lx_v - 0.52, ly_v, lx_v - 0.92, ly_v, lx_v - 1.00, ly_v,
        lv_vals, "right", x_ch, y_ch, show_params, font_size, baseline = "middle"
      ))
    } else if (isTRUE(has_so)) {
      fo_idx <- seq_len(min(n_fac, n_lv))
      layers <- c(layers, .path_stub_layers(
        lx_v[fo_idx] + 0.52, ly_v[fo_idx], lx_v[fo_idx] + 0.88, ly_v[fo_idx],
        lx_v[fo_idx] + 0.96, ly_v[fo_idx], lv_vals[fo_idx], "left",
        x_ch, y_ch, show_params, font_size, baseline = "middle"
      ))
      if (n_lv > n_fac) {
        so_i <- (n_fac + 1L):n_lv
        layers <- c(layers, .path_stub_layers(
          lx_v[so_i], ly_v[so_i] + 0.58, lx_v[so_i], ly_v[so_i] + 0.96,
          lx_v[so_i], ly_v[so_i] + 1.04, lv_vals[so_i], "center",
          x_ch, y_ch, show_params, font_size, baseline = "bottom"
        ))
      }
    } else {
      layers <- c(layers, .path_stub_layers(
        lx_v, ly_v + 0.58, lx_v, ly_v + 0.96, lx_v, ly_v + 1.04,
        lv_vals, "center", x_ch, y_ch, show_params, font_size, baseline = "bottom"
      ))
    }
  }

  # 7. Indicator & latent means / intercepts
  if (isTRUE(show_means)) {
    if (!is.null(latent_means) && length(latent_means) >= 1L) {
      n_lm <- min(length(latent_means), length(lat_x))
      lm_v <- as.numeric(latent_means[seq_len(n_lm)])
      ok <- is.finite(lm_v)
      if (any(ok)) {
        idx_ok <- which(ok)
        x_off <- ifelse(isTRUE(has_so) & idx_ok > n_fac, 0.85, 0.65)
        lat_m_df <- data.frame(
          x = if (isTRUE(rotated)) lat_x[idx_ok] - 0.55 else lat_x[idx_ok] - x_off,
          y = if (isTRUE(rotated)) lat_y[idx_ok] + 0.62 else lat_y[idx_ok] + 0.18,
          lbl = sprintf("\u03bc=%.2f", lm_v[idx_ok]),
          stringsAsFactors = FALSE
        )
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(lat_m_df) |>
          jaspGraphsNg::vl_mark_text(
            fontSize = max(8, as.numeric(font_size) - 1.5),
            align = "right", baseline = "middle", clip = TRUE
          ) |>
          jaspGraphsNg::vl_encode(x = x_ch("x"), y = y_ch("y"), text = jaspGraphsNg::vl_text("lbl"))
      }
    }
    if (!is.null(intercepts) && length(intercepts) == n_ind) {
      iv <- as.numeric(intercepts)
      ok <- is.finite(iv)
      if (any(ok)) {
        ind_m_df <- data.frame(
          x = if (isTRUE(rotated)) ind_x[ok] + bw + 0.15 else ind_x[ok],
          y = if (isTRUE(rotated)) ind_y[ok] + bh + 0.20 else ind_y[ok] - bh - 1.25,
          lbl = sprintf("\u03bc=%.2f", iv[ok]),
          stringsAsFactors = FALSE
        )
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ind_m_df) |>
          jaspGraphsNg::vl_mark_text(
            fontSize = max(8, as.numeric(font_size) - 1.5),
            align = if (isTRUE(rotated)) "left" else "center",
            clip = TRUE
          ) |>
          jaspGraphsNg::vl_encode(x = x_ch("x"), y = y_ch("y"), text = jaspGraphsNg::vl_text("lbl"))
      }
    }
  }

  spec <- jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height), view = list(stroke = NULL))
  if (!is.null(edge_df) && nrow(edge_df) > 0L) {
    spec <- spec |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  spec
}

.plot_misfit_heatmap <- function(res_cor, labels, width = 460L, height = 420L) {
  n <- length(labels)
  if (n < 2L) return(NULL)
  mat <- abs(as.matrix(res_cor))
  if (!identical(dim(mat), c(n, n))) return(NULL)
  mat[upper.tri(mat, diag = FALSE)] <- NA_real_
  jaspGraphsNg::jg_heatmap(
    row_labels   = labels,
    col_labels   = labels,
    values       = mat,
    value_label  = "|Residual r|",
    annotate     = TRUE,
    value_format = ".2f",
    color_scheme = "blues",
    domain_mid   = NULL,
    width        = as.integer(width),
    height       = as.integer(height)
  )
}

.lca_merge_category_order <- function(seqs) {
  nodes <- character(0)
  adj <- list()
  undir <- list()

  for (seq in seqs) {
    u_seq <- unique(as.character(seq))
    u_seq <- u_seq[!is.na(u_seq) & nzchar(u_seq)]
    for (item in u_seq) {
      if (!(item %in% nodes)) {
        nodes <- c(nodes, item)
        adj[[item]] <- character(0)
        undir[[item]] <- character(0)
      }
    }
    if (length(u_seq) >= 2L) {
      for (k in seq_len(length(u_seq) - 1L)) {
        a <- u_seq[k]; b <- u_seq[k + 1L]
        if (!identical(a, b)) {
          if (!(b %in% adj[[a]])) adj[[a]] <- c(adj[[a]], b)
          if (!(b %in% undir[[a]])) undir[[a]] <- c(undir[[a]], b)
          if (!(a %in% undir[[b]])) undir[[b]] <- c(undir[[b]], a)
        }
      }
    }
  }
  if (length(nodes) == 0L) return(character(0))
  first_pos <- stats::setNames(seq_along(nodes), nodes)

  visited <- character(0)
  result <- character(0)
  for (start in nodes) {
    if (start %in% visited) next
    comp <- character(0)
    queue <- start
    visited <- c(visited, start)
    while (length(queue) > 0L) {
      cur <- queue[1L]
      queue <- queue[-1L]
      comp <- c(comp, cur)
      nbs <- undir[[cur]]
      if (length(nbs) > 0L) {
        nbs <- nbs[order(first_pos[nbs])]
        for (nb in nbs) {
          if (!(nb %in% visited)) {
            visited <- c(visited, nb)
            queue <- c(queue, nb)
          }
        }
      }
    }

    in_deg <- stats::setNames(integer(length(comp)), comp)
    for (u in comp) {
      for (v in adj[[u]]) {
        if (v %in% comp) in_deg[[v]] <- in_deg[[v]] + 1L
      }
    }

    ready <- comp[in_deg[comp] == 0L]
    ready <- ready[order(first_pos[ready])]
    emitted <- character(0)
    while (length(ready) > 0L) {
      u <- ready[1L]
      ready <- ready[-1L]
      emitted <- c(emitted, u)
      nbs_out <- adj[[u]]
      if (length(nbs_out) > 0L) {
        nbs_out <- nbs_out[order(first_pos[nbs_out])]
        for (v in nbs_out) {
          if (v %in% comp) {
            in_deg[[v]] <- in_deg[[v]] - 1L
            if (in_deg[[v]] == 0L) {
              ready <- c(ready, v)
              ready <- ready[order(first_pos[ready])]
            }
          }
        }
      }
    }

    if (length(emitted) < length(comp)) {
      rem <- comp[order(first_pos[comp])]
      rem <- rem[!(rem %in% emitted)]
      emitted <- c(emitted, rem)
    }
    result <- c(result, emitted)
  }

  result
}

.plot_lca_item_probs <- function(prob_df, indicator_labels, class_levels,
                                 rotate_labels = FALSE, show_legend = FALSE,
                                 width = 520L, panel_height = 170L) {
  if (nrow(prob_df) == 0L) return(NULL)
  ind_lbls <- vapply(as.character(indicator_labels), jaspNg::jasp_decode, character(1L), USE.NAMES = FALSE)
  n_ind <- length(ind_lbls)
  df <- prob_df
  df$indicator    <- vapply(as.character(df$indicator), jaspNg::jasp_decode, character(1L), USE.NAMES = FALSE)
  df$class        <- vapply(as.character(df$class), jaspNg::jasp_decode, character(1L), USE.NAMES = FALSE)
  df$category     <- vapply(as.character(df$category), jaspNg::jasp_decode, character(1L), USE.NAMES = FALSE)
  df$category_key <- vapply(as.character(df$category_key), jaspNg::jasp_decode, character(1L), USE.NAMES = FALSE)

  # Compute exact per-indicator bar bounds centered over ticks 0..(n_ind-1)
  group_w <- 0.78
  cats_by_ind <- lapply(ind_lbls, function(lbl) unique(df$category[df$indicator == lbl]))
  names(cats_by_ind) <- ind_lbls
  keys_by_ind <- lapply(ind_lbls, function(lbl) unique(df$category_key[df$indicator == lbl]))
  names(keys_by_ind) <- ind_lbls
  ind_idx <- match(df$indicator, ind_lbls) - 1L
  ind_idx[is.na(ind_idx)] <- 0L
  bar_lo <- numeric(nrow(df))
  bar_hi <- numeric(nrow(df))
  for (r in seq_len(nrow(df))) {
    cats <- cats_by_ind[[df$indicator[r]]]
    if (is.null(cats) || length(cats) == 0L) cats <- df$category[r]
    n_c <- max(length(cats), 1L)
    pos <- match(df$category[r], cats) - 1L
    if (is.na(pos)) pos <- 0L
    slot_w <- group_w / n_c
    gap <- min(0.03, 0.10 * slot_w)
    bar_lo[r] <- (ind_idx[r] - 0.5 * group_w) + pos * slot_w + 0.5 * gap
    bar_hi[r] <- (ind_idx[r] - 0.5 * group_w) + (pos + 1L) * slot_w - 0.5 * gap
  }
  df$bar_lo <- bar_lo
  df$bar_hi <- bar_hi
  df$y0     <- 0.0

  color_field <- if (isTRUE(show_legend)) "category_key" else "category"
  color_seqs <- if (isTRUE(show_legend)) keys_by_ind else cats_by_ind
  color_dom <- .lca_merge_category_order(color_seqs)
  leg <- jaspGraphsNg::vl_legend(title = "Response Category")
  ax_x <- jaspGraphsNg::vl_axis(
    title      = NULL,
    values     = as.list(seq.int(0L, length.out = n_ind)),
    labelExpr  = jaspGraphsNg::jg_build_label_expr(ind_lbls),
    labelAngle = if (isTRUE(rotate_labels)) -45 else 0,
    labelAlign = if (isTRUE(rotate_labels)) "right" else "center",
    grid       = FALSE
  )
  sc_x <- jaspGraphsNg::vl_scale(domain = c(-0.55, max(n_ind - 1L, 0L) + 0.55), nice = FALSE, zero = FALSE)

  base <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_bar(opacity = 0.88, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("bar_lo", title = NULL, scale = sc_x, axis = ax_x),
      x2      = jaspGraphsNg::vl_field("bar_hi"),
      y       = jaspGraphsNg::vl_q("probability", title = "Probability", scale = jaspGraphsNg::vl_scale(domain = c(0, 1))),
      y2      = jaspGraphsNg::vl_field("y0"),
      color   = jaspGraphsNg::vl_n(color_field, title = "Response Category", sort = as.list(color_dom), legend = leg),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("class:N", title = "Class"),
        jaspGraphsNg::vl_tooltip("indicator:N", title = "Indicator"),
        jaspGraphsNg::vl_tooltip("category:N", title = "Category"),
        jaspGraphsNg::vl_tooltip("probability:Q", format = ".3f", title = "Probability")
      )
    ) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(panel_height))

  jaspGraphsNg::vl_facet(
    base,
    row = jaspGraphsNg::vl_n("class", title = NULL, sort = as.list(class_levels)),
    spacing = 22L
  )
}
