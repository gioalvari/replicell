# Figure 2A reconstruction: volcano plot of T2D vs ND beta-cell DEGs
# (Bandesh et al., EMBO J 2026, Fig. 2A layout).
#
# Base R graphics only. Usage:
#   source("stats/R/fig2a_plot.R")
#   plot_fig2a(tab, "out/fig2a", "Replicell · refit")
#
# `tab`: data.frame with columns gene, log2fc, fdr (0..1), selected (logical,
# thresholds applied by the caller), optional p_value (not plotted; the
# original panel uses -log10(FDR) on the y axis).

FIG2A_COL_UP <- "#7B2D8E"    # purple, up-regulated
FIG2A_COL_DOWN <- "#3FA9D6"  # light blue, down-regulated
FIG2A_COL_NS <- "#C8C8C8"    # grey, not selected
FIG2A_COL_LINE <- "#8C8C8C"

.fig2a_validate <- function(tab, fc_threshold, fdr_threshold) {
  stopifnot(is.data.frame(tab))
  need <- c("gene", "log2fc", "fdr", "selected")
  miss <- setdiff(need, names(tab))
  if (length(miss)) stop("tab is missing columns: ", paste(miss, collapse = ", "))
  if (!is.logical(tab$selected)) stop("`selected` must be logical")
  if (!is.numeric(tab$log2fc) || !is.numeric(tab$fdr)) stop("log2fc and fdr must be numeric")
  if (!nrow(tab)) stop("no rows to plot")
  bad <- !is.finite(tab$log2fc) | !is.finite(tab$fdr) | is.na(tab$selected) |
    is.na(tab$gene) | !nzchar(as.character(tab$gene))
  if (any(bad)) stop(sum(bad), " invalid rows (missing/non-finite values or empty gene); ",
                     "first at row ", which(bad)[1])
  if (any(tab$fdr < 0 | tab$fdr > 1)) stop("`fdr` must lie in [0, 1]")
  expected <- abs(tab$log2fc) >= fc_threshold & tab$fdr <= fdr_threshold
  if (any(expected != tab$selected)) {
    stop(sum(expected != tab$selected), " rows where `selected` disagrees with ",
         "abs(log2fc) >= ", fc_threshold, " & fdr <= ", fdr_threshold)
  }
  tab
}

# Greedy label placement in priority order. For each label try candidate
# positions (preferred side first, then the opposite side, above, below);
# accept the first one that stays inside the plot box, overlaps no placed
# label or reserved box, and covers no data point other than its own.
# Labels with no valid position are skipped rather than crowded in.
# Returns data.frame(i, x, y) of left-edge / vertical-centre positions.
.fig2a_place_labels <- function(x, y, lab, prefer_right, px, py, cex, occupied) {
  usr <- par("usr")
  w <- strwidth(lab, cex = cex); h <- strheight("Mg", cex = cex) * 1.1
  gx <- strwidth("m", cex = cex) * 0.45; gy <- h * 0.15
  # point radius in user units (pch 16 at cex 0.35), used to pad boxes
  rx <- strwidth("o", cex = 0.35) * 0.5; ry <- strheight("o", cex = 0.35) * 0.5
  padx <- diff(usr[1:2]) * 0.005; pady <- diff(usr[3:4]) * 0.005
  out <- NULL; boxes <- occupied
  for (i in seq_along(lab)) {
    right <- c(x[i] + gx, y[i]); left <- c(x[i] - gx - w[i], y[i])
    above <- c(x[i] - w[i] / 2, y[i] + h / 2 + gy)
    below <- c(x[i] - w[i] / 2, y[i] - h / 2 - gy)
    cands <- if (prefer_right[i]) list(right, left, above, below) else list(left, right, above, below)
    for (cd in cands) {
      b <- c(cd[1], cd[1] + w[i], cd[2] - h / 2, cd[2] + h / 2)
      if (b[1] < usr[1] + padx || b[2] > usr[2] - padx ||
          b[3] < usr[3] + pady || b[4] > usr[4] - pady) next
      if (!is.null(boxes) && any(b[1] < boxes[, 2] & b[2] > boxes[, 1] &
                                   b[3] < boxes[, 4] & b[4] > boxes[, 3])) next
      hit <- px > b[1] - rx & px < b[2] + rx & py > b[3] - ry & py < b[4] + ry
      hit <- hit & !(px == x[i] & py == y[i])
      if (any(hit)) next
      boxes <- rbind(boxes, b); out <- rbind(out, data.frame(i = i, x = cd[1], y = cd[2]))
      break
    }
  }
  out
}

#' Draw the Figure 2A volcano to `<output_prefix>.png` and `.pdf`.
#'
#' @param tab data.frame (see header).
#' @param output_prefix path without extension; existing files are never
#'   overwritten.
#' @param provenance short attribution string printed below the panel.
#' @param fc_threshold,fdr_threshold draw the dashed reference lines and
#'   are checked against `selected`: every row must satisfy
#'   selected == (abs(log2fc) >= fc_threshold & fdr <= fdr_threshold), else
#'   the call fails. Default 0.585 = log2(1.5) (the paper's axis shows the
#'   rounded value 0.59) and FDR 0.05.
#'   Rows with missing/non-finite values or empty gene make the call fail.
#' @param n_label_up,n_label_down max label candidates per side, by smallest
#'   FDR among selected genes (the original label set is not specified).
#'   Candidates that cannot be placed inside the box without overlapping
#'   another label or a data point are skipped.
#' @return invisibly, the two written paths.
plot_fig2a <- function(tab, output_prefix, provenance,
                       fc_threshold = 0.585, fdr_threshold = 0.05,
                       n_label_up = 25, n_label_down = 12,
                       width_in = 3.6, height_in = 3.7, dpi = 600) {
  stopifnot(is.character(provenance), length(provenance) == 1)
  tab <- .fig2a_validate(tab, fc_threshold, fdr_threshold)
  files <- paste0(output_prefix, c(".png", ".pdf"))
  if (any(file.exists(files))) {
    stop("refusing to overwrite: ", paste(files[file.exists(files)], collapse = ", "))
  }
  dir.create(dirname(output_prefix), showWarnings = FALSE, recursive = TRUE)

  # FDR == 0 cannot be shown on a log scale: floor at the smallest positive
  # value / 10 and report it, instead of dropping or clipping points.
  fdr <- tab$fdr
  if (any(fdr == 0)) {
    pos <- fdr[fdr > 0]
    floor_v <- if (length(pos)) min(pos) / 10 else 1e-300
    message("fig2a: ", sum(fdr == 0), " FDR == 0 values floored at ", signif(floor_v, 2))
    fdr[fdr == 0] <- floor_v
  }
  tab$y <- -log10(fdr)
  up <- tab$selected & tab$log2fc > 0
  dn <- tab$selected & tab$log2fc < 0
  tab$col <- ifelse(up, FIG2A_COL_UP, ifelse(dn, FIG2A_COL_DOWN, FIG2A_COL_NS))
  n_up <- sum(up); n_dn <- sum(dn)

  # Symmetric x range covering all data; ticks every 3 like the original.
  xmax <- max(3, ceiling(max(abs(tab$log2fc)) / 3) * 3)
  ymax <- max(tab$y) * 1.04

  draw <- function() {
    op <- par(mar = c(4.6, 3.6, 0.6, 0.6), mgp = c(2.1, 0.5, 0), tcl = -0.25,
              las = 1, cex.axis = 0.75, cex.lab = 0.85, family = "sans")
    on.exit(par(op))
    plot.new(); plot.window(xlim = c(-xmax, xmax), ylim = c(0, ymax), xaxs = "r")
    abline(v = c(-fc_threshold, fc_threshold), h = -log10(fdr_threshold),
           lty = 2, col = FIG2A_COL_LINE, lwd = 0.8)
    # non-selected underneath, then selected
    o <- order(tab$selected)
    points(tab$log2fc[o], tab$y[o], pch = 16, cex = 0.35, col = tab$col[o])
    box(lwd = 0.8)
    ticks <- seq(-xmax, xmax, by = 3)
    axis(1, at = ticks, labels = ticks, lwd = 0, lwd.ticks = 0.8)
    # threshold ticks with labels on a lower line, as in the original
    axis(1, at = c(-fc_threshold, fc_threshold), labels = FALSE, lwd = 0,
         lwd.ticks = 0.8)
    mtext(format(-fc_threshold), side = 1, at = -fc_threshold, adj = 1,
          line = 1.25, cex = 0.62)
    mtext(format(fc_threshold), side = 1, at = fc_threshold, adj = 0,
          line = 1.25, cex = 0.62)
    axis(2, lwd = 0, lwd.ticks = 0.8)
    title(xlab = expression(log[2] ~ "(Fold change)"), line = 2.6)
    title(ylab = expression(-log[10] ~ "(FDR)"), line = 2.2)

    # DEG counts, computed from data
    # arrows drawn as segments (font-independent; quartz Helvetica lacks U+2191)
    x0 <- -xmax * 0.88
    cnt <- function(n, yy, col, dir) {
      text(x0, yy, n, col = col, adj = c(0, 0.5), cex = 1.0, font = 2)
      ax <- x0 + strwidth(n, cex = 1.0, font = 2) + strwidth("m", cex = 0.6)
      h <- strheight("0", cex = 1.0) * 0.5
      arrows(ax, yy - dir * h, ax, yy + dir * h, length = 0.04, lwd = 1.6, col = col)
      ax + strwidth("m", cex = 0.6)
    }
    r1 <- cnt(n_up, ymax * 0.80, FIG2A_COL_UP, 1)
    r2 <- cnt(n_dn, ymax * 0.73, FIG2A_COL_DOWN, -1)
    hc <- strheight("0", cex = 1.0)
    count_box <- c(x0, max(r1, r2), ymax * 0.73 - hc, ymax * 0.80 + hc)

    # gene labels: up prefer right, down prefer left (as original); all
    # labels share one occupancy set so sides cannot collide either.
    cex_l <- 0.42
    pick <- function(idx, n) {
      if (!any(idx) || n <= 0) return(tab[0, ])
      s <- tab[idx, ]; s[order(s$fdr, -abs(s$log2fc)), ][seq_len(min(n, sum(idx))), ]
    }
    su <- pick(up, n_label_up); sd <- pick(dn, n_label_down)
    cand <- rbind(su, sd)
    cand <- cand[order(cand$fdr, -abs(cand$log2fc)), ]
    if (nrow(cand)) {
      pl <- .fig2a_place_labels(cand$log2fc, cand$y, as.character(cand$gene),
                                cand$log2fc > 0, tab$log2fc, tab$y, cex_l,
                                rbind(count_box))
      if (!is.null(pl)) {
        text(pl$x, pl$y, cand$gene[pl$i], adj = c(0, 0.5), cex = cex_l,
             col = cand$col[pl$i])
      }
      message("fig2a: labelled ", if (is.null(pl)) 0 else nrow(pl), " of ",
              nrow(cand), " candidate genes")
    }

    mtext(provenance, side = 1, line = 3.6, adj = 1, cex = 0.5, col = "#6E6E6E")
  }

  png(files[1], width = width_in, height = height_in, units = "in", res = dpi,
      type = if (capabilities("aqua")) "quartz" else "cairo")
  tryCatch(draw(), finally = dev.off())
  # cairo_pdf embeds the arrow glyphs; plain pdf() cannot encode them.
  if (capabilities("cairo")) {
    cairo_pdf(files[2], width = width_in, height = height_in)
  } else {
    pdf(files[2], width = width_in, height = height_in, useDingbats = FALSE)
  }
  tryCatch(draw(), finally = dev.off())
  invisible(files)
}
