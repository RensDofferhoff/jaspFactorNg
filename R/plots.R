# Native theme-free Vega-Lite v6 plot builders for `jaspFactorNg` (zero hardcoded theme fonts/colors).
# Delegates core charts to `jaspGraphsNg`:
# - `jg_scree_plot()` for NoF / PCA / EFA scree plots
# - `jg_node_edge_graph()` for PCA / EFA / CFA path diagrams (plus thin covariance/variance/mean overlays)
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

.path_cor_arc_layers <- function(factor_cor, fac_x, fac_y, factor_labels, rotated,
                                 x_ch, y_ch, show_params, font_size) {
  n_fac <- length(fac_x)
  if (is.null(factor_cor) || n_fac < 2L || !is.matrix(factor_cor)) return(list())
  arc_parts <- list()
  arc_lbls <- list()
  t_seq <- seq(0, 1, length.out = 17L)
  for (a in seq_len(n_fac - 1L)) {
    for (b in (a + 1L):n_fac) {
      cv <- as.numeric(factor_cor[a, b])
      if (!is.finite(cv) || abs(cv) < 1e-6) next
      bulge <- 0.65 + 0.45 * (b - a)
      if (isTRUE(rotated)) {
        p0x <- fac_x[a] - 0.35; p0y <- fac_y[a]
        p2x <- fac_x[b] - 0.35; p2y <- fac_y[b]
        cx  <- min(p0x, p2x) - bulge; cy <- 0.5 * (p0y + p2y)
      } else {
        p0x <- fac_x[a]; p0y <- fac_y[a] + 0.35
        p2x <- fac_x[b]; p2y <- fac_y[b] + 0.35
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
        x = bx[9L], y = by[9L], lbl = sprintf("%.2f", cv), stringsAsFactors = FALSE
      )
    }
  }
  if (length(arc_parts) == 0L) return(list())
  out <- list(
    jaspGraphsNg::vl_chart(do.call(rbind, arc_parts)) |>
      jaspGraphsNg::vl_mark_line(strokeDash = c(4, 3), strokeWidth = 1.4, opacity = 0.72, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = x_ch("x"), y = y_ch("y"),
        detail = jaspGraphsNg::vl_n("arc_id"), order = jaspGraphsNg::vl_q("step"),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("pair:N", title = "Correlation"),
          jaspGraphsNg::vl_tooltip("cor:Q", format = ".3f", title = "r")
        )
      )
  )
  if (isTRUE(show_params)) {
    out[[2L]] <- jaspGraphsNg::vl_chart(do.call(rbind, arc_lbls)) |>
      jaspGraphsNg::vl_mark_text(fontSize = max(8, as.numeric(font_size) - 1), clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_ch("x"), y = y_ch("y"), text = jaspGraphsNg::vl_text("lbl"))
  }
  out
}

.path_stub_layers <- function(x, y, x2, y2, tx, ty, vals, align, x_ch, y_ch, show_params, font_size) {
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
      jaspGraphsNg::vl_mark_text(fontSize = max(8, as.numeric(font_size) - 1), align = align, clip = TRUE) |>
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
                               width = 560L,
                               height = NULL) {
  L <- as.matrix(loadings_mat)
  n_ind <- nrow(L)
  n_fac <- ncol(L)
  if (n_ind < 1L || n_fac < 1L) return(NULL)

  if (isTRUE(reorder_indicators) && n_fac > 1L) {
    ord <- order(apply(abs(L), 1L, which.max))
    L <- L[ord, , drop = FALSE]
    indicator_labels <- indicator_labels[ord]
    if (!is.null(resid_var)) resid_var <- resid_var[ord]
    if (!is.null(intercepts)) intercepts <- intercepts[ord]
  }

  has_so <- !is.null(second_order) && length(second_order$weights) > 0L
  if (is.null(height)) {
    height <- if (isTRUE(rotated)) max(300L, 48L * max(n_ind, n_fac) + 70L) else if (has_so) 460L else 340L
  }

  if (isTRUE(rotated)) {
    fac_x <- rep(if (has_so) 4.0 else 2.6, n_fac); fac_y <- .path_spread(n_fac, 1.5, 8.5)
    ind_x <- rep(if (has_so) 8.2 else 7.8, n_ind); ind_y <- .path_spread(n_ind, 0.8, 9.2)
    so_x  <- if (has_so) 1.2 else numeric(0);      so_y  <- if (has_so) 5.0 else numeric(0)
  } else {
    fac_x <- .path_spread(n_fac, 8.2, 1.8); fac_y <- rep(if (has_so) 5.6 else 7.4, n_fac)
    ind_x <- .path_spread(n_ind, 9.1, 0.9); ind_y <- rep(2.2, n_ind)
    so_x  <- if (has_so) 5.0 else numeric(0); so_y <- if (has_so) 8.6 else numeric(0)
  }

  fac_ids <- paste0("fac_", seq_len(n_fac))
  ind_ids <- paste0("ind_", seq_len(n_ind))
  so_lbl  <- if (has_so) (second_order$label %||% "Second-Order") else character(0)

  nodes_df <- data.frame(
    id          = c(fac_ids, if (has_so) "so_1", ind_ids),
    label       = .trunc_lbl(c(factor_labels, so_lbl, indicator_labels), 14L),
    x           = c(fac_x, so_x, ind_x),
    y           = c(fac_y, so_y, ind_y),
    `Node Type` = c(rep("Latent Factor", n_fac + as.integer(has_so)), rep("Indicator", n_ind)),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  e_from <- character(0); e_to <- character(0); e_w <- numeric(0)
  for (j in seq_len(n_fac)) {
    for (i in seq_len(n_ind)) {
      w <- as.numeric(L[i, j])
      if (is.finite(w) && abs(w) >= cutoff) {
        e_from <- c(e_from, fac_ids[j]); e_to <- c(e_to, ind_ids[i]); e_w <- c(e_w, w)
      }
    }
  }
  if (has_so) {
    for (k in seq_along(second_order$indices)) {
      w <- as.numeric(second_order$weights[k])
      if (is.finite(w)) {
        e_from <- c(e_from, "so_1"); e_to <- c(e_to, fac_ids[second_order$indices[k]]); e_w <- c(e_w, w)
      }
    }
  }
  edges_df <- if (length(e_w) > 0L) {
    data.frame(from = e_from, to = e_to, Loading = e_w, lbl = sprintf("%.2f", e_w), stringsAsFactors = FALSE)
  } else NULL

  x_dom <- c(-1.4, 11.2)
  y_dom <- c(-1.4, 11.0)
  base_spec <- jaspGraphsNg::jg_node_edge_graph(
    nodes_df    = nodes_df,
    edges_df    = edges_df,
    directed    = TRUE,
    node_label  = "label",
    node_group  = "Node Type",
    edge_weight = if (!is.null(edges_df)) "Loading" else NULL,
    edge_label  = if (isTRUE(show_params) && !is.null(edges_df)) "lbl" else NULL,
    edge_sign   = !is.null(edges_df),
    x_domain    = x_dom,
    y_domain    = y_dom,
    width       = as.integer(width),
    height      = as.integer(height)
  )

  sc_x <- jaspGraphsNg::vl_scale(domain = x_dom, nice = FALSE, zero = FALSE)
  sc_y <- jaspGraphsNg::vl_scale(domain = y_dom, nice = FALSE, zero = FALSE)
  x_ch <- function(f) jaspGraphsNg::vl_q(f, axis = NULL, scale = sc_x)
  y_ch <- function(f) jaspGraphsNg::vl_q(f, axis = NULL, scale = sc_y)

  extra <- .path_cor_arc_layers(factor_cor, fac_x, fac_y, factor_labels, rotated, x_ch, y_ch, show_params, font_size)

  if (isTRUE(show_variances) && !is.null(resid_var)) {
    extra <- c(extra, if (isTRUE(rotated)) {
      .path_stub_layers(ind_x + 0.35, ind_y, ind_x + 0.95, ind_y, ind_x + 1.10, ind_y,
                        resid_var, "left", x_ch, y_ch, show_params, font_size)
    } else {
      .path_stub_layers(ind_x, ind_y - 0.35, ind_x, ind_y - 0.95, ind_x, ind_y - 1.15,
                        resid_var, "center", x_ch, y_ch, show_params, font_size)
    })
  }
  if (isTRUE(show_variances) && !is.null(latent_var) && length(latent_var) == n_fac) {
    extra <- c(extra, if (isTRUE(rotated)) {
      .path_stub_layers(fac_x - 0.35, fac_y, fac_x - 0.90, fac_y, fac_x - 1.05, fac_y,
                        latent_var, "right", x_ch, y_ch, show_params, font_size)
    } else {
      .path_stub_layers(fac_x, fac_y + 0.35, fac_x, fac_y + 0.90, fac_x, fac_y + 1.10,
                        latent_var, "center", x_ch, y_ch, show_params, font_size)
    })
  }

  if (isTRUE(show_means)) {
    mean_parts <- list()
    if (!is.null(latent_means) && length(latent_means) == n_fac && any(is.finite(latent_means))) {
      ok <- is.finite(latent_means)
      mean_parts[[length(mean_parts) + 1L]] <- data.frame(
        x = fac_x[ok], y = if (isTRUE(rotated)) fac_y[ok] - 0.65 else fac_y[ok] + 1.45,
        lbl = sprintf("\u03bc=%.2f", latent_means[ok]), stringsAsFactors = FALSE
      )
    }
    if (!is.null(intercepts) && any(is.finite(intercepts))) {
      ok <- is.finite(intercepts)
      mean_parts[[length(mean_parts) + 1L]] <- data.frame(
        x = if (isTRUE(rotated)) ind_x[ok] + 0.65 else ind_x[ok],
        y = if (isTRUE(rotated)) ind_y[ok] + 0.45 else ind_y[ok] - 1.45,
        lbl = sprintf("\u03bc=%.2f", intercepts[ok]), stringsAsFactors = FALSE
      )
    }
    if (length(mean_parts) > 0L) {
      extra[[length(extra) + 1L]] <- jaspGraphsNg::vl_chart(do.call(rbind, mean_parts)) |>
        jaspGraphsNg::vl_mark_text(fontSize = max(8, as.numeric(font_size) - 1.5), clip = TRUE) |>
        jaspGraphsNg::vl_encode(x = x_ch("x"), y = y_ch("y"), text = jaspGraphsNg::vl_text("lbl"))
    }
  }

  if (length(extra) == 0L) return(base_spec)
  jaspGraphsNg::vl_layer(c(extra, list(base_spec))) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height), view = list(stroke = NULL))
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

.plot_lca_item_probs <- function(prob_df, indicator_labels, class_levels,
                                 rotate_labels = FALSE, show_legend = FALSE,
                                 width = 520L, panel_height = 170L) {
  if (nrow(prob_df) == 0L) return(NULL)
  cat_keys <- unique(prob_df$category_key)
  leg <- if (isTRUE(show_legend)) jaspGraphsNg::vl_legend(title = "Response Category") else NULL
  ax_x <- jaspGraphsNg::vl_axis(title = NULL, labelAngle = if (isTRUE(rotate_labels)) -45 else 0)

  base <- jaspGraphsNg::vl_chart(prob_df) |>
    jaspGraphsNg::vl_mark_bar(opacity = 0.88, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_n("indicator", title = NULL, sort = as.list(indicator_labels), axis = ax_x),
      xOffset = jaspGraphsNg::vl_n("category_key", sort = as.list(cat_keys)),
      y       = jaspGraphsNg::vl_q("probability", title = "Probability", scale = jaspGraphsNg::vl_scale(domain = c(0, 1))),
      color   = jaspGraphsNg::vl_n("category_key", title = "Response Category", sort = as.list(cat_keys), legend = leg),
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
