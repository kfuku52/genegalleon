treevis_posterior_amino_acids <- strsplit("ACDEFGHIKLMNPQRSTVWY", "", fixed = TRUE)[[1L]]

treevis_ancestral_site_palette <- function(palette) {
    aa_colors <- palette[intersect(names(palette), treevis_posterior_amino_acids)]
    distinct <- names(aa_colors)[!duplicated(unname(aa_colors))]
    new_colors <- setdiff(treevis_posterior_amino_acids, distinct)
    available <- setdiff(scales::hue_pal()(2L * length(treevis_posterior_amino_acids)), unname(palette))
    palette[new_colors] <- available[seq_along(new_colors)]
    palette
}

treevis_posterior_sectors <- function(posteriors, selected_sites) {
    columns <- c("branch_id", "site", "amino_acid", "posterior")
    if (!all(columns %in% names(posteriors)) || !nrow(posteriors)) {
        stop("Ancestral-site posteriors require branch_id, site, amino_acid and posterior columns.")
    }
    aa <- treevis_posterior_amino_acids
    d <- posteriors[columns]
    d$branch_id <- as.character(d$branch_id)
    d$site_index <- match(d$site, selected_sites)
    state_order <- match(d$amino_acid, aa)
    if (anyNA(d$branch_id) || any(!nzchar(d$branch_id)) || anyNA(d$site_index) || anyNA(state_order) ||
        !is.numeric(d$posterior) || any(!is.finite(d$posterior) | d$posterior < 0 | d$posterior > 1)) {
        stop("Ancestral-site posteriors contain an invalid branch, site, amino acid or probability.")
    }
    if (anyDuplicated(d[c("branch_id", "site_index", "amino_acid")])) {
        stop("Ancestral-site posteriors contain duplicate branch/site/amino acid rows.")
    }
    d <- d[order(d$branch_id, d$site_index, state_order), , drop = FALSE]
    site_group <- interaction(d$branch_id, d$site_index, drop = TRUE)
    totals <- stats::ave(d$posterior, site_group, FUN = sum)
    if (any(table(site_group) != length(aa)) || any(abs(totals - 1) > 1e-3)) {
        stop("Each ancestral branch/site must have all 20 probabilities summing to one.")
    }
    # Rounded .state values can sum slightly above or below one.
    share <- d$posterior / totals
    d$end <- stats::ave(share, site_group, FUN = cumsum)
    d$start <- d$end - share
    d[share > 0, , drop = FALSE]
}

treevis_event_node_diameter_pt <- function(size) {
    # Shape 19 has a radius of 0.375 times the glyph size. Include the
    # stroke around the circle (one grid line-width unit is 0.75 PDF points).
    stroke <- treevis_event_node_stroke * ggplot2::.stroke / 2
    0.75 * (size * ggplot2::.pt + 2 * stroke)
}

GeomAncestralSitePies <- ggplot2::ggproto(
    "GeomAncestralSitePies", ggplot2::Geom,
    required_aes = c("x", "y", "label"),
    draw_key = ggplot2::draw_key_blank,
    draw_panel = function(data, panel_params, coord, sectors, palette, diameter_pt) {
        nodes <- coord$transform(data, panel_params)
        node_index <- match(sectors$branch_id, nodes$label)
        outline <- 0.25
        radius <- grid::unit((diameter_pt - 0.75 * outline) / 2, "bigpts")
        spacing <- grid::unit(diameter_pt, "bigpts") + grid::unit(0.10, "mm")
        x <- grid::unit(nodes$x[node_index], "npc") + spacing * sectors$site_index
        y <- grid::unit(nodes$y[node_index], "npc")
        angles <- Map(function(start, end) {
            # The smaller glyphs require fewer vertices for the same
            # physical accuracy as a larger circle.
            pi / 2 - 2 * pi * c(NA_real_, seq(start, end, length.out = 2L + ceiling(24 * (end - start))))
        }, sectors$start, sectors$end)
        counts <- lengths(angles)
        vertices <- rep.int(seq_along(counts), counts)
        theta <- unlist(angles, use.names = FALSE)
        delta_x <- radius * ifelse(is.na(theta), 0, cos(theta))
        delta_y <- radius * ifelse(is.na(theta), 0, sin(theta))
        centres <- !duplicated(sectors[c("branch_id", "site_index")])
        grid::grobTree(
            grid::polygonGrob(x[vertices] + delta_x,
                              y[vertices] + delta_y,
                              id.lengths = counts,
                              gp = grid::gpar(fill = unname(palette[sectors$amino_acid]), col = NA),
                              name = "treevis-ancestral-site-sectors"),
            grid::circleGrob(x[centres], y[centres], r = radius,
                             gp = grid::gpar(fill = NA, col = "grey35", lwd = outline),
                             name = "treevis-ancestral-site-outlines")
        )
    }
)

treevis_add_ancestral_site_pies <- function(tree, posteriors, selected_sites, palette, point_size) {
    if (is.null(tree)) stop("Place the tree panel before ancestral-site pies.")
    sectors <- treevis_posterior_sectors(posteriors, selected_sites)
    nodes <- tree$data[!is.na(tree$data$isTip) & !tree$data$isTip, c("branch_id", "x", "y")]
    ids <- unique(sectors$branch_id)
    index <- match(ids, nodes$branch_id)
    if (anyNA(index) || anyDuplicated(nodes$branch_id) || any(!is.finite(as.matrix(nodes[index, c("x", "y")])))) {
        stop("Ancestral-site pies require unique, plotted internal branch IDs.")
    }
    tree + ggplot2::layer(
        data = nodes[index, , drop = FALSE],
        mapping = ggplot2::aes(x = .data[["x"]], y = .data[["y"]], label = .data[["branch_id"]]),
        geom = GeomAncestralSitePies, stat = "identity", position = "identity",
        inherit.aes = FALSE, show.legend = FALSE,
        params = list(sectors = sectors, palette = palette, diameter_pt = treevis_event_node_diameter_pt(point_size))
    )
}
