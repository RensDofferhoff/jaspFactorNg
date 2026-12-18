# Native theme-free Vega-Lite v6 plot builders for `jaspFactorNg` (zero hardcoded theme fonts/colors).

.plot_scree <- function(real_eigs, sim_eigs = NULL, sim_label = NULL,
                        threshold = 1.0, x_label = "Component",
                        width = 480L, height = 320L) {
  p <- length(real_eigs)
  if (p < 1L) return(NULL)

  has_sim <- !is.null(sim_eigs) && length(sim_eigs) == p
  idx <- seq_len(p)
  if (has_sim) {
    s_lbl <- sim_label %||% "Simulated data"
    df_lines <- data.frame(
      idx    = c(idx, idx),
      ev     = c(as.numeric(real_eigs), as.numeric(sim_eigs)),
      series = c(rep("Data", p), rep(s_lbl, p)),
      stringsAsFactors = FALSE
    )
    series_ord <- c("Data", s_lbl)
  } else {
    df_lines <- data.frame(
      idx    = idx,
      ev     = as.numeric(real_eigs),
      series = rep("Data", p),
      stringsAsFactors = FALSE
    )
    series_ord <- "Data"
  }

  x_axis <- jaspGraphsNg::vl_axis(title = x_label, values = idx, format = "d", grid = FALSE)
  x_scale <- jaspGraphsNg::vl_scale(domain = c(0.6, p + 0.4), nice = FALSE, zero = FALSE)
  y_axis <- jaspGraphsNg::vl_axis(title = "Eigenvalue")
  y_scale <- jaspGraphsNg::vl_scale(zero = FALSE)

  x_enc <- jaspGraphsNg::vl_q("idx", title = x_label, axis = x_axis, scale = x_scale)
  y_enc <- jaspGraphsNg::vl_q("ev", title = "Eigenvalue", axis = y_axis, scale = y_scale)

  layers <- list()

  if (is.finite(threshold)) {
    df_thr <- data.frame(y = as.numeric(threshold))
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_thr) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(5, 4), strokeWidth = 1.4, opacity = 0.7) |>
      jaspGraphsNg::vl_encode(
        y = jaspGraphsNg::vl_q("y", title = "Eigenvalue", axis = y_axis, scale = y_scale)
      )
  }

  tt <- list(
    jaspGraphsNg::vl_tooltip("idx:Q", format = "d", title = x_label),
    jaspGraphsNg::vl_tooltip("ev:Q", format = ".3f", title = "Eigenvalue")
  )
  if (has_sim) {
    tt <- c(list(jaspGraphsNg::vl_tooltip("series:N", title = "Source")), tt)
    leg <- jaspGraphsNg::vl_legend(title = "Source")
    col_enc <- jaspGraphsNg::vl_n("series", title = "Source", sort = series_ord, legend = leg)
    shp_enc <- jaspGraphsNg::vl_n("series", title = "Source", sort = series_ord, legend = leg)

    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_lines) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.0) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, color = col_enc)

    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_lines) |>
      jaspGraphsNg::vl_mark_point(filled = TRUE, size = 65) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, color = col_enc, shape = shp_enc, tooltip = tt)

    return(
      jaspGraphsNg::vl_layer(layers) |>
        jaspGraphsNg::vl_resolve_scale(color = "shared", shape = "shared") |>
        jaspGraphsNg::vl_resolve_legend(color = "shared", shape = "shared") |>
        jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
    )
  }

  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_lines) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0) |>
    jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)

  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_lines) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 65) |>
    jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, tooltip = tt)

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

.trunc_lbl <- function(s, max_ch = 16L) {
  s <- as.character(s)
  ifelse(nchar(s) > max_ch, paste0(substr(s, 1L, max_ch - 1L), "\u2026"), s)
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
                               width = 560L,
                               height = NULL) {
  L <- as.matrix(loadings_mat)
  n_ind <- nrow(L)
  n_fac <- ncol(L)
  if (n_ind < 1L || n_fac < 1L) return(NULL)

  if (isTRUE(reorder_indicators) && n_fac > 1L) {
    strongest <- apply(abs(L), 1L, which.max)
    ord <- order(strongest)
    L <- L[ord, , drop = FALSE]
    indicator_labels <- indicator_labels[ord]
    if (!is.null(resid_var)) resid_var <- resid_var[ord]
    if (!is.null(intercepts)) intercepts <- intercepts[ord]
  }

  has_so <- !is.null(second_order) && length(second_order$weights) > 0L
  if (is.null(height)) {
    height <- if (isTRUE(rotated)) max(300L, 48L * max(n_ind, n_fac) + 70L) else if (has_so) 460L else 340L
  }

  spread_pos <- function(k, lo, hi) {
    if (k == 1L) return(0.5 * (lo + hi))
    seq(hi, lo, length.out = k)
  }

  # Node positions in [0, 10] x [0, 10]
  if (isTRUE(rotated)) {
    x_so  <- 1.0
    x_fac <- if (has_so) 3.8 else 2.4
    x_ind <- if (has_so) 8.2 else 7.8
    y_fac <- spread_pos(n_fac, 1.5, 8.5)
    y_ind <- spread_pos(n_ind, 0.8, 9.2)
    fac_x <- rep(x_fac, n_fac); fac_y <- y_fac
    ind_x <- rep(x_ind, n_ind); ind_y <- y_ind
    so_x  <- if (has_so) x_so else numeric(0)
    so_y  <- if (has_so) 5.0 else numeric(0)
  } else {
    y_so  <- 8.8
    y_fac <- if (has_so) 5.8 else 7.6
    y_ind <- 2.2
    x_fac <- spread_pos(n_fac, 8.2, 1.8)
    x_ind <- spread_pos(n_ind, 9.1, 0.9)
    fac_x <- x_fac; fac_y <- rep(y_fac, n_fac)
    ind_x <- x_ind; ind_y <- rep(y_ind, n_ind)
    so_x  <- if (has_so) 5.0 else numeric(0)
    so_y  <- if (has_so) y_so else numeric(0)
  }

  # Build edges: factor -> indicator
  edge_rows <- list()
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
        xe <- x1 - ux * 0.55; ye <- y1 - uy * 0.55
      } else {
        xs <- x0; ys <- y0; xe <- x1; ye <- y1
      }
      xm <- xs + 0.58 * (xe - xs)
      ym <- ys + 0.58 * (ye - ys)
      edge_rows[[length(edge_rows) + 1L]] <- list(
        from   = factor_labels[j],
        to     = indicator_labels[i],
        x      = xs, y = ys, x2 = xe, y2 = ye,
        xm     = xm, ym = ym,
        weight = w,
        abs_w  = min(1.5, abs(w)),
        sign   = if (w >= 0) "Positive" else "Negative",
        lbl    = sprintf("%.2f", w)
      )
    }
  }

  if (has_so) {
    so_lbl <- second_order$label %||% "Second-Order"
    for (k in seq_along(second_order$indices)) {
      fi <- second_order$indices[k]
      w <- as.numeric(second_order$weights[k])
      if (!is.finite(w)) next
      x0 <- so_x[1L]; y0 <- so_y[1L]
      x1 <- fac_x[fi]; y1 <- fac_y[fi]
      dx <- x1 - x0; dy <- y1 - y0
      dist <- sqrt(dx^2 + dy^2)
      ux <- if (dist > 1e-6) dx / dist else 0
      uy <- if (dist > 1e-6) dy / dist else 0
      xs <- x0 + ux * 0.55; ys <- y0 + uy * 0.55
      xe <- x1 - ux * 0.55; ye <- y1 - uy * 0.55
      edge_rows[[length(edge_rows) + 1L]] <- list(
        from   = so_lbl,
        to     = factor_labels[fi],
        x      = xs, y = ys, x2 = xe, y2 = ye,
        xm     = xs + 0.5 * (xe - xs), ym = ys + 0.5 * (ye - ys),
        weight = w,
        abs_w  = min(1.5, abs(w)),
        sign   = if (w >= 0) "Positive" else "Negative",
        lbl    = sprintf("%.2f", w)
      )
    }
  }

  ax_none <- jaspGraphsNg::vl_axis(title = NULL, labels = FALSE, ticks = FALSE, domain = FALSE, grid = FALSE)
  sc_x <- jaspGraphsNg::vl_scale(domain = c(-0.4, 10.6), nice = FALSE, zero = FALSE)
  sc_y <- jaspGraphsNg::vl_scale(domain = c(-0.4, 10.4), nice = FALSE, zero = FALSE)
  x_ch <- function(f) jaspGraphsNg::vl_q(f, title = NULL, axis = ax_none, scale = sc_x)
  y_ch <- function(f) jaspGraphsNg::vl_q(f, title = NULL, axis = ax_none, scale = sc_y)

  layers <- list()

  if (length(edge_rows) > 0L) {
    edge_df <- do.call(rbind, lapply(edge_rows, as.data.frame, stringsAsFactors = FALSE))
    sign_enc <- jaspGraphsNg::vl_n(
      "sign",
      title = "Direction",
      sort = c("Positive", "Negative"),
      legend = jaspGraphsNg::vl_legend(title = "Path Sign")
    )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(edge_df) |>
      jaspGraphsNg::vl_mark_rule(opacity = 0.82) |>
      jaspGraphsNg::vl_encode(
        x           = x_ch("x"),
        y           = y_ch("y"),
        x2          = jaspGraphsNg::vl_field("x2"),
        y2          = jaspGraphsNg::vl_field("y2"),
        strokeWidth = jaspGraphsNg::vl_q("abs_w", scale = jaspGraphsNg::vl_scale(domain = c(0, 1.5), range = c(0.8, 3.0)), legend = NULL),
        color       = sign_enc,
        tooltip     = list(
          jaspGraphsNg::vl_tooltip("from:N", title = "From"),
          jaspGraphsNg::vl_tooltip("to:N", title = "To"),
          jaspGraphsNg::vl_tooltip("weight:Q", format = ".3f", title = "Loading")
        )
      )

    # Small directional arrow endpoints on manifest side
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(edge_df) |>
      jaspGraphsNg::vl_mark_point(filled = TRUE, size = 34, opacity = 0.85) |>
      jaspGraphsNg::vl_encode(
        x     = x_ch("x2"),
        y     = y_ch("y2"),
        color = sign_enc
      )

    if (isTRUE(show_params)) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(edge_df) |>
        jaspGraphsNg::vl_mark_text(fontSize = max(8, as.numeric(font_size) - 1), fontWeight = "bold") |>
        jaspGraphsNg::vl_encode(
          x    = x_ch("xm"),
          y    = y_ch("ym"),
          text = jaspGraphsNg::vl_n("lbl")
        )
    }
  }

  # Factor correlation Bezier arcs
  if (!is.null(factor_cor) && n_fac >= 2L && is.matrix(factor_cor)) {
    arc_parts <- list()
    arc_lbls <- list()
    t_seq <- seq(0, 1, length.out = 17L)
    for (a in seq_len(n_fac - 1L)) {
      for (b in (a + 1L):n_fac) {
        cv <- as.numeric(factor_cor[a, b])
        if (!is.finite(cv) || abs(cv) < 1e-6) next
        span <- b - a
        bulge <- 0.65 + 0.45 * span
        if (isTRUE(rotated)) {
          p0x <- fac_x[a] - 0.55; p0y <- fac_y[a]
          p2x <- fac_x[b] - 0.55; p2y <- fac_y[b]
          cx  <- min(p0x, p2x) - bulge; cy <- 0.5 * (p0y + p2y)
        } else {
          p0x <- fac_x[a]; p0y <- fac_y[a] + 0.55
          p2x <- fac_x[b]; p2y <- fac_y[b] + 0.55
          cx  <- 0.5 * (p0x + p2x); cy <- max(p0y, p2y) + bulge
        }
        bx <- (1 - t_seq)^2 * p0x + 2 * (1 - t_seq) * t_seq * cx + t_seq^2 * p2x
        by <- (1 - t_seq)^2 * p0y + 2 * (1 - t_seq) * t_seq * cy + t_seq^2 * p2y
        aid <- sprintf("cor_%d_%d", a, b)
        arc_parts[[length(arc_parts) + 1L]] <- data.frame(
          arc_id = rep(aid, length(t_seq)),
          step   = seq_along(t_seq),
          x      = bx,
          y      = by,
          cor    = rep(cv, length(t_seq)),
          pair   = rep(paste(factor_labels[a], "\u2194", factor_labels[b]), length(t_seq)),
          stringsAsFactors = FALSE
        )
        arc_lbls[[length(arc_lbls) + 1L]] <- data.frame(
          x = bx[9L], y = by[9L], lbl = sprintf("%.2f", cv), stringsAsFactors = FALSE
        )
      }
    }
    if (length(arc_parts) > 0L) {
      arc_df <- do.call(rbind, arc_parts)
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(arc_df) |>
        jaspGraphsNg::vl_mark_line(strokeDash = c(4, 3), strokeWidth = 1.4, opacity = 0.72) |>
        jaspGraphsNg::vl_encode(
          x      = x_ch("x"),
          y      = y_ch("y"),
          detail = jaspGraphsNg::vl_n("arc_id"),
          order  = jaspGraphsNg::vl_q("step"),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("pair:N", title = "Correlation"),
            jaspGraphsNg::vl_tooltip("cor:Q", format = ".3f", title = "r")
          )
        )
      if (isTRUE(show_params)) {
        aldf <- do.call(rbind, arc_lbls)
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(aldf) |>
          jaspGraphsNg::vl_mark_text(fontSize = max(8, as.numeric(font_size) - 1)) |>
          jaspGraphsNg::vl_encode(x = x_ch("x"), y = y_ch("y"), text = jaspGraphsNg::vl_n("lbl"))
      }
    }
  }

  # Latent nodes (circles)
  lat_labels <- c(factor_labels, if (has_so) (second_order$label %||% "Second-Order"))
  lat_df <- data.frame(
    x     = c(fac_x, so_x),
    y     = c(fac_y, so_y),
    label = .trunc_lbl(lat_labels, 14L),
    full  = lat_labels,
    kind  = rep("Latent Factor", length(lat_labels)),
    stringsAsFactors = FALSE
  )
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(lat_df) |>
    jaspGraphsNg::vl_mark_point(shape = "circle", size = 1800, filled = TRUE, fillOpacity = 0.12, strokeWidth = 1.8) |>
    jaspGraphsNg::vl_encode(
      x = x_ch("x"), y = y_ch("y"),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("full:N", title = "Factor"),
        jaspGraphsNg::vl_tooltip("kind:N", title = "Node Type")
      )
    )
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(lat_df) |>
    jaspGraphsNg::vl_mark_text(fontSize = as.numeric(font_size), fontWeight = "bold") |>
    jaspGraphsNg::vl_encode(x = x_ch("x"), y = y_ch("y"), text = jaspGraphsNg::vl_n("label"))

  # Indicator nodes (rectangles)
  bw <- if (isTRUE(rotated)) 0.85 else 0.42
  bh <- if (isTRUE(rotated)) 0.34 else 0.42
  ind_df <- data.frame(
    x     = ind_x,
    y     = ind_y,
    x_lo  = ind_x - bw,
    x_hi  = ind_x + bw,
    y_lo  = ind_y - bh,
    y_hi  = ind_y + bh,
    label = .trunc_lbl(indicator_labels, 14L),
    full  = indicator_labels,
    resid = if (!is.null(resid_var)) as.numeric(resid_var) else rep(NA_real_, n_ind),
    stringsAsFactors = FALSE
  )
  ind_tt <- list(jaspGraphsNg::vl_tooltip("full:N", title = "Indicator"))
  if (!is.null(resid_var)) {
    ind_tt <- c(ind_tt, list(jaspGraphsNg::vl_tooltip("resid:Q", format = ".3f", title = "Residual / Uniqueness")))
  }
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ind_df) |>
    jaspGraphsNg::vl_mark_rect(cornerRadius = 3, fillOpacity = 0.08, strokeWidth = 1.4) |>
    jaspGraphsNg::vl_encode(
      x = x_ch("x_lo"), x2 = jaspGraphsNg::vl_field("x_hi"),
      y = y_ch("y_lo"), y2 = jaspGraphsNg::vl_field("y_hi"),
      tooltip = ind_tt
    )
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ind_df) |>
    jaspGraphsNg::vl_mark_text(fontSize = as.numeric(font_size)) |>
    jaspGraphsNg::vl_encode(x = x_ch("x"), y = y_ch("y"), text = jaspGraphsNg::vl_n("label"))

  # Residual variance stubs + labels
  if (isTRUE(show_variances) && !is.null(resid_var)) {
    ok_r <- is.finite(resid_var)
    if (any(ok_r)) {
      if (isTRUE(rotated)) {
        res_df <- data.frame(
          x  = ind_x[ok_r] + bw,
          x2 = ind_x[ok_r] + bw + 0.55,
          y  = ind_y[ok_r],
          y2 = ind_y[ok_r],
          tx = ind_x[ok_r] + bw + 0.70,
          ty = ind_y[ok_r],
          lbl = sprintf("%.2f", resid_var[ok_r]),
          stringsAsFactors = FALSE
        )
        t_align <- "left"
      } else {
        res_df <- data.frame(
          x  = ind_x[ok_r],
          x2 = ind_x[ok_r],
          y  = ind_y[ok_r] - bh,
          y2 = ind_y[ok_r] - bh - 0.55,
          tx = ind_x[ok_r],
          ty = ind_y[ok_r] - bh - 0.75,
          lbl = sprintf("%.2f", resid_var[ok_r]),
          stringsAsFactors = FALSE
        )
        t_align <- "center"
      }
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(res_df) |>
        jaspGraphsNg::vl_mark_rule(strokeDash = c(3, 2), strokeWidth = 1.2, opacity = 0.7) |>
        jaspGraphsNg::vl_encode(x = x_ch("x"), y = y_ch("y"), x2 = jaspGraphsNg::vl_field("x2"), y2 = jaspGraphsNg::vl_field("y2"))
      if (isTRUE(show_params)) {
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(res_df) |>
          jaspGraphsNg::vl_mark_text(fontSize = max(8, as.numeric(font_size) - 1), align = t_align) |>
          jaspGraphsNg::vl_encode(x = x_ch("tx"), y = y_ch("ty"), text = jaspGraphsNg::vl_n("lbl"))
      }
    }
  }

  # Optional latent factor variance stubs + labels
  if (isTRUE(show_variances) && !is.null(latent_var) && length(latent_var) == n_fac) {
    ok_lv <- is.finite(latent_var)
    if (any(ok_lv)) {
      if (isTRUE(rotated)) {
        lv_df <- data.frame(
          x = fac_x[ok_lv] - 0.55, x2 = fac_x[ok_lv] - 1.05,
          y = fac_y[ok_lv], y2 = fac_y[ok_lv],
          tx = fac_x[ok_lv] - 1.20, ty = fac_y[ok_lv],
          lbl = sprintf("%.2f", latent_var[ok_lv]),
          stringsAsFactors = FALSE
        )
        lv_align <- "right"
      } else {
        lv_df <- data.frame(
          x = fac_x[ok_lv], x2 = fac_x[ok_lv],
          y = fac_y[ok_lv] + 0.55, y2 = fac_y[ok_lv] + 1.00,
          tx = fac_x[ok_lv], ty = fac_y[ok_lv] + 1.18,
          lbl = sprintf("%.2f", latent_var[ok_lv]),
          stringsAsFactors = FALSE
        )
        lv_align <- "center"
      }
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(lv_df) |>
        jaspGraphsNg::vl_mark_rule(strokeDash = c(3, 2), strokeWidth = 1.2, opacity = 0.7) |>
        jaspGraphsNg::vl_encode(x = x_ch("x"), y = y_ch("y"), x2 = jaspGraphsNg::vl_field("x2"), y2 = jaspGraphsNg::vl_field("y2"))
      if (isTRUE(show_params)) {
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(lv_df) |>
          jaspGraphsNg::vl_mark_text(fontSize = max(8, as.numeric(font_size) - 1), align = lv_align) |>
          jaspGraphsNg::vl_encode(x = x_ch("tx"), y = y_ch("ty"), text = jaspGraphsNg::vl_text("lbl"))
      }
    }
  }

  # Optional latent factor means
  if (isTRUE(show_means) && !is.null(latent_means) && length(latent_means) == n_fac) {
    ok_lm <- is.finite(latent_means)
    if (any(ok_lm)) {
      lm_df <- data.frame(
        x   = if (isTRUE(rotated)) fac_x[ok_lm] else fac_x[ok_lm],
        y   = if (isTRUE(rotated)) fac_y[ok_lm] - 0.75 else fac_y[ok_lm] + 1.55,
        lbl = sprintf("\u03bc=%.2f", latent_means[ok_lm]),
        stringsAsFactors = FALSE
      )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(lm_df) |>
        jaspGraphsNg::vl_mark_text(fontSize = max(8, as.numeric(font_size) - 1.5)) |>
        jaspGraphsNg::vl_encode(x = x_ch("x"), y = y_ch("y"), text = jaspGraphsNg::vl_text("lbl"))
    }
  }

  # Optional indicator intercept / mean labels
  if (isTRUE(show_means) && !is.null(intercepts)) {
    ok_m <- is.finite(intercepts)
    if (any(ok_m)) {
      m_df <- data.frame(
        x   = if (isTRUE(rotated)) ind_x[ok_m] + bw + 0.15 else ind_x[ok_m],
        y   = if (isTRUE(rotated)) ind_y[ok_m] + bh + 0.20 else ind_y[ok_m] - bh - 1.20,
        lbl = sprintf("\u03bc=%.2f", intercepts[ok_m]),
        stringsAsFactors = FALSE
      )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(m_df) |>
        jaspGraphsNg::vl_mark_text(fontSize = max(8, as.numeric(font_size) - 1.5)) |>
        jaspGraphsNg::vl_encode(x = x_ch("x"), y = y_ch("y"), text = jaspGraphsNg::vl_text("lbl"))
    }
  }

  out <- jaspGraphsNg::vl_layer(layers)
  if (length(edge_rows) > 0L) {
    out <- out |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  out |> jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height), view = list(stroke = NULL))
}

.plot_misfit_heatmap <- function(res_cor, labels, width = 460L, height = 420L) {
  n <- length(labels)
  if (n < 2L) return(NULL)
  rows_list <- list()
  for (i in seq_len(n)) {
    for (j in seq_len(i)) {
      v <- abs(as.numeric(res_cor[i, j]))
      if (!is.finite(v)) next
      rows_list[[length(rows_list) + 1L]] <- list(
        var_x = labels[j],
        var_y = labels[i],
        val   = round(v, 6L),
        lbl   = sub("^0\\.", ".", sprintf("%.2f", v))
      )
    }
  }
  if (length(rows_list) == 0L) return(NULL)
  df_hm <- do.call(rbind, lapply(rows_list, as.data.frame, stringsAsFactors = FALSE))
  max_v <- max(max(df_hm$val, na.rm = TRUE), 0.1)
  df_hm$txt_col <- ifelse(df_hm$val > 0.55 * max_v, "#ffffff", "#0f172a")

  ax_x <- jaspGraphsNg::vl_axis(title = NULL, labelAngle = -45)
  ax_y <- jaspGraphsNg::vl_axis(title = NULL)
  sc_x <- jaspGraphsNg::vl_scale(domain = as.list(labels))
  sc_y <- jaspGraphsNg::vl_scale(domain = as.list(labels))

  l_rect <- jaspGraphsNg::vl_chart(df_hm) |>
    jaspGraphsNg::vl_mark_rect() |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_n("var_x", title = NULL, axis = ax_x, scale = sc_x),
      y = jaspGraphsNg::vl_n("var_y", title = NULL, axis = ax_y, scale = sc_y),
      color = jaspGraphsNg::vl_q(
        "val",
        title = "|Residual r|",
        scale = jaspGraphsNg::vl_scale(scheme = "blues", domain = c(0, max_v)),
        legend = jaspGraphsNg::vl_legend(title = "|Residual r|")
      ),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("var_y:N", title = "Row"),
        jaspGraphsNg::vl_tooltip("var_x:N", title = "Column"),
        jaspGraphsNg::vl_tooltip("val:Q", format = ".3f", title = "|Residual r|")
      )
    )

  l_text <- jaspGraphsNg::vl_chart(df_hm) |>
    jaspGraphsNg::vl_mark_text(fontSize = 10) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_n("var_x", title = NULL, axis = ax_x, scale = sc_x),
      y     = jaspGraphsNg::vl_n("var_y", title = NULL, axis = ax_y, scale = sc_y),
      text  = jaspGraphsNg::vl_text("lbl"),
      color = jaspGraphsNg::vl_n("txt_col", scale = NULL, legend = NULL)
    )

  jaspGraphsNg::vl_layer(l_rect, l_text) |>
    jaspGraphsNg::vl_resolve_scale(color = "independent") |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height), view = list(stroke = NULL))
}

.plot_lca_item_probs <- function(prob_df, indicator_labels, class_levels,
                                 rotate_labels = FALSE, show_legend = FALSE,
                                 width = 520L, panel_height = 170L) {
  if (nrow(prob_df) == 0L) return(NULL)
  cat_keys <- unique(prob_df$category_key)
  leg <- if (isTRUE(show_legend)) jaspGraphsNg::vl_legend(title = "Response Category") else NULL
  ax_x <- jaspGraphsNg::vl_axis(title = "", labelAngle = if (isTRUE(rotate_labels)) -45 else 0)

  base <- jaspGraphsNg::vl_chart(prob_df) |>
    jaspGraphsNg::vl_mark_bar(opacity = 0.88) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_n("indicator", title = "", sort = as.list(indicator_labels), axis = ax_x),
      xOffset = jaspGraphsNg::vl_n("category_key", sort = as.list(cat_keys)),
      y       = jaspGraphsNg::vl_q("probability", title = "Probability", scale = jaspGraphsNg::vl_scale(domain = c(0, 1))),
      color   = jaspGraphsNg::vl_n("category_key", title = "Category", sort = as.list(cat_keys), legend = leg),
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
    spacing = 12L
  )
}
