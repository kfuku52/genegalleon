if (!requireNamespace("genegalleon.treevis", quietly = TRUE)) {
  stop("genegalleon.treevis is not installed in the active runtime.")
}
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(genegalleon.treevis))
# Plotting helpers may open the default device during this test. Keep it off disk.
pdf(NULL)

# Focused transfer marks use exact internal nodes, with no family-wide marking.
focus_marker <- getFromNamespace('add_focused_hgt_node_marks', 'genegalleon.treevis')
focus_plot <- ggplot(data.frame(x=c(1,2,3), y=c(1,2,3), isTip=c(TRUE,FALSE,FALSE),
                              hgtfocus_event_count=c(0,1,0), hgtfocus_node_label=c('', 'HGT1 UFB=90', '')))
marked <- focus_marker(focus_plot, list(font_size=6, font_size_factor=0.352777778))
marked_layers <- ggplot_build(marked)$data
if (nrow(marked_layers[[1]]) != 1 || marked_layers[[1]]$x != 2) stop('Focused HGT marker mapped to wrong node.')
if (marked_layers[[1]]$colour != '#b34d00' || marked_layers[[1]]$shape != 23) stop('Focused HGT marker style is incorrect.')
if (marked_layers[[2]]$label != 'HGT1 UFB=90') stop('Focused HGT label lost exact branch support.')
if (marked$scales$get_scales('shape')$name != 'UFB = Ultrafast bootstrap') stop('Focused HGT legend must spell out UFB.')
if (marked_layers[[2]]$fill != 'white') stop('Focused HGT label needs an opaque background over branch lines.')
unmarked <- focus_plot
unmarked$data$hgtfocus_event_count <- 0
if (length(focus_marker(unmarked, list())$layers) != 0) stop('Empty focused cohort should not add marks.')
focus_plot$data$isTip[[2]] <- TRUE
if (!inherits(try(focus_marker(focus_plot, list()), silent=TRUE), 'try-error')) stop('Terminal focused HGT node was accepted.')

# The focused diamond must not recolor the existing branching-event legend keys.
legend_fixture <- data.frame(x=1:3, y=1:3, isTip=FALSE,
                            node_category=c('D', 'H', 'S'),
                            hgtfocus_event_count=c(0, 1, 0))
event_plot <- ggplot(legend_fixture, aes(x=x, y=y)) +
  geom_point(aes(colour=node_category), show.legend=TRUE) +
  scale_colour_manual(values=c(D='red', H='darkturquoise', S='blue'),
                      labels=c(D='Duplication', H='Transfer', S='Speciation'),
                      name='Branching event')
grob_descendants <- function(g) {
  nested <- c(g$grobs, as.list(g$children))
  c(list(g), unlist(lapply(nested, grob_descendants), recursive=FALSE))
}
legend_point_colors <- function(plot, title) {
  descendants <- grob_descendants(ggplotGrob(plot))
  guides <- Filter(function(g) {
    inherits(g, 'gtable') && any(grepl('^key-', g$layout$name)) &&
      any(vapply(grob_descendants(g),
                 function(child) inherits(child, 'text') && identical(child$label, title), logical(1)))
  }, descendants)
  if (length(guides) != 1) stop('Could not identify the requested legend guide.')
  points <- Filter(function(g) inherits(g, 'points'), grob_descendants(guides[[1]]))
  unname(vapply(points, function(g) g$gp$col, character(1)))
}
baseline_keys <- legend_point_colors(event_plot, 'Branching event')
focused_legend_plot <- focus_marker(event_plot, list())
focused_keys <- legend_point_colors(focused_legend_plot, 'Branching event')
if (length(baseline_keys) != 3 || !identical(focused_keys, baseline_keys)) {
  stop('Focused HGT overlay changed the branching-event legend keys.')
}
focus_keys <- legend_point_colors(focused_legend_plot, 'Focused HGT node')
if (!any(vapply(focus_keys, function(colour) identical(col2rgb(colour), col2rgb('#b34d00')), logical(1)))) {
  stop('Focused HGT diamond lost its own orange legend key.')
}

# 1) tidy_df_tip: group order and tip order are stable and numeric conversion works.
df_tip <- data.frame(
  label = c("g2", "g1"),
  y = c(2, 1),
  B = c("2", "4"),
  A = c("1", "3"),
  stringsAsFactors = FALSE
)
df_trait <- data.frame(B = c(2, 4), A = c(1, 3), row.names = c("g2", "g1"))
tidy <- tidy_df_tip(df_tip, df_trait)
if (nrow(tidy) != 4) stop("tidy_df_tip returned unexpected row count.")
if (!all(levels(tidy$group) == c("A", "B"))) stop("tidy_df_tip group order is incorrect.")

# 1b) get_df_trait: column-relative scaling gives every measured column a 0-1 maximum.
b_trait_scale <- data.frame(
  node_name = c("g1", "g2", "g3", "n1"),
  so_event = c("L", "L", "L", "S"),
  hgt_Cand = c(0, 4, 2, 99),
  hgt_SameSK = c(0, 1, 1, 9),
  hgt_Syn = c(NA, 0.25, 0.5, 1),
  stringsAsFactors = FALSE
)
trait_colrel <- get_df_trait(b_trait_scale, "no", "colrel", "hgt_")
if (abs(trait_colrel["g2", "Cand"] - 1) > 1e-9) stop("colrel should scale Cand to its leaf maximum.")
if (abs(trait_colrel["g3", "Cand"] - 0.5) > 1e-9) stop("colrel should preserve relative Cand values.")
if (abs(trait_colrel["g2", "SameSK"] - 1) > 1e-9) stop("colrel should preserve binary 0-1 columns.")
if (abs(trait_colrel["g3", "Syn"] - 1) > 1e-9) stop("colrel should scale continuous columns to one.")
if (!is.na(trait_colrel["g1", "Syn"])) stop("colrel should preserve missing values.")

# 2) get_rel_widths: --rel_widths override string is parsed and applied.
dummy_tip_plot <- ggplot(data.frame(label = c("a", "bb"), x = c(0, 0), y = c(1, 2))) + geom_blank(aes(x = x, y = y))
dummy_tip_plot$data$label <- factor(dummy_tip_plot$data$label, levels = dummy_tip_plot$data$label)
g <- list(tree = ggplot(), tiplabel = dummy_tip_plot)
w <- get_rel_widths(g, "tree,2,tiplabel,1")
if (!("tree" %in% names(w) && "tiplabel" %in% names(w))) stop("get_rel_widths missing expected keys.")
if (abs(unname(w["tree"]) - 2) > 1e-9) stop("get_rel_widths did not apply tree override.")
if (abs(unname(w["tiplabel"]) - 1) > 1e-9) stop("get_rel_widths did not apply tiplabel override.")

# 2b) get_rel_widths: dynamically named recoded site-state panels use site-panel sizing.
dummy_site_state_plot <- ggplot(data.frame(x = c(1, 2, 3), y = c(1, 1, 1))) +
  geom_blank(aes(x = x, y = y)) +
  scale_x_continuous(limits = c(0.5, 3.5))
g_state <- list(tree = ggplot(), site_state_dayhoff6 = dummy_site_state_plot)
w_state <- get_rel_widths(g_state, "")
if (!("site_state_dayhoff6" %in% names(w_state))) stop("get_rel_widths missing recoded site-state key.")
expected_site_state_width <- treevis_site_panel_width(3) / (1.5 + treevis_site_panel_width(3))
if (abs(unname(w_state["site_state_dayhoff6"]) - expected_site_state_width) > 1e-9) stop("get_rel_widths did not size recoded site-state panel.")

# 2c) treevis_wrap_axis_label: long site-panel axis labels are wrapped at word boundaries.
wrapped_site_xlab <- treevis_wrap_axis_label("Recoded state (dayhoff6)")
if (!identical(wrapped_site_xlab, "Recoded\nstate\n(dayhoff6)")) stop("treevis_wrap_axis_label should wrap long site-panel labels.")
if (!treevis_should_wrap_site_axis_label("Amino acid position (aa)", c(130, 323))) stop("Narrow site panels should wrap long x-axis labels.")
if (treevis_should_wrap_site_axis_label("Amino acid position (aa)", seq_len(12))) stop("Wide site panels should keep x-axis labels unwrapped.")

# 2d) Ortholog panels reserve enough width and use compact four-line axis labels.
g_ortholog <- list(tree = ggplot(), "ortholog,Arabidopsis_thaliana_" = ggplot())
w_ortholog <- get_rel_widths(g_ortholog, "")
expected_ortholog_width <- 0.76 / (1.5 + 0.76)
if (abs(unname(w_ortholog["ortholog,Arabidopsis_thaliana_"]) - expected_ortholog_width) > 1e-9) {
  stop("get_rel_widths should allocate the expanded default width to ortholog panels.")
}
expected_ortholog_xlab <- expression(atop(displaystyle(italic("Arabidopsis")), displaystyle(atop(displaystyle(italic("thaliana")), displaystyle(atop(displaystyle("closest"), displaystyle("gene")))))))
if (!identical(treevis_ortholog_axis_label("Arabidopsis_thaliana_"), expected_ortholog_xlab)) {
  stop("treevis_ortholog_axis_label should preserve the exported plotmath label.")
}

# 2e) read_site_state_alignment: recoded symbols are preserved as plain characters.
site_state_fasta <- tempfile(fileext = ".fa")
writeLines(c(">g1", "ABZ09", ">g2", "CFY18"), site_state_fasta)
site_state_tidy <- read_site_state_alignment(site_state_fasta)
if (!all(colnames(site_state_tidy) == c("name", "position", "character"))) stop("read_site_state_alignment returned unexpected columns.")
if (!all(c("B", "Z", "0", "9") %in% site_state_tidy$character)) stop("read_site_state_alignment should preserve recoded symbols.")

# 2f) treevis_tidy_msa: ggmsa-free alignment tidying preserves names, positions, and characters.
aa_tidy <- treevis_tidy_msa(list(g1 = c("A", "d", "-"), g2 = "CEG"))
if (!all(colnames(aa_tidy) == c("name", "position", "character"))) stop("treevis_tidy_msa returned unexpected columns.")
if (!all(aa_tidy$character %in% c("A", "D", "-", "C", "E", "G"))) stop("treevis_tidy_msa should uppercase amino-acid symbols.")
if (!identical(levels(aa_tidy$name), c("g2", "g1"))) stop("treevis_tidy_msa should use reversed input order for factor levels.")
letter_palette <- treevis_ggmsa_letter_palette()
if (!identical(unname(letter_palette["A"]), "#FF5005")) stop("LETTER palette should keep ggmsa-compatible color for A.")
if (!identical(unname(letter_palette["D"]), "#740AFF")) stop("LETTER palette should keep ggmsa-compatible color for D.")
if (!identical(unname(letter_palette["-"]), "#FFFFFF")) stop("LETTER palette should keep gaps white.")
g_site_state_in <- list(
  tree = list(
    data = data.frame(
      isTip = c(TRUE, TRUE),
      label = c("g1", "g2"),
      branch_id = c(1, 2),
      y = c(1, 2),
      stringsAsFactors = FALSE
    )
  )
)
args_site_state <- list(font_size = 6, font_size_factor = 0.352777778, margins = c(0, 0, 0, 0))
g_site_state_out <- add_site_state_column(
  g_site_state_in,
  args_site_state,
  site_state_tidy,
  c(1, 3, 5),
  qname = "site_state_dayhoff6",
  xlab = "Recoded state (dayhoff6)"
)
if (!("site_state_dayhoff6" %in% names(g_site_state_out))) stop("add_site_state_column should add named recoded site-state panel.")
site_state_text_size <- g_site_state_out[["site_state_dayhoff6"]][["layers"]][[3]][["aes_params"]][["size"]]
expected_text_size <- args_site_state[["font_size"]] * args_site_state[["font_size_factor"]]
if (abs(site_state_text_size - expected_text_size) > 1e-9) stop("add_site_state_column should use ggplot text-size units for recoded symbols.")
if (!grepl("\n", g_site_state_out[["site_state_dayhoff6"]][["labels"]][["x"]], fixed = TRUE)) stop("add_site_state_column should wrap long x-axis labels.")
site_state_axis_title_size <- g_site_state_out[["site_state_dayhoff6"]][["theme"]][["axis.title.x"]][["size"]]
if (abs(site_state_axis_title_size - args_site_state[["font_size"]]) > 1e-9) stop("add_site_state_column should keep the standard x-axis title size.")
invisible(ggplot_build(g_site_state_out[["site_state_dayhoff6"]]))

g_amino_site_out <- add_amino_acid_site_column(
  g_site_state_in,
  args_site_state,
  aa_tidy,
  c(1, 2),
  qname = "amino_acid_site",
  xlab = "Amino acid position (aa)"
)
if (!("amino_acid_site" %in% names(g_amino_site_out))) stop("add_amino_acid_site_column should add an amino-acid site panel.")
amino_text_size <- g_amino_site_out[["amino_acid_site"]][["layers"]][[3]][["aes_params"]][["size"]]
if (abs(amino_text_size - site_state_text_size) > 1e-9) stop("Amino-acid and site-state panels should use the same text size.")
if (!grepl("\n", g_amino_site_out[["amino_acid_site"]][["labels"]][["x"]], fixed = TRUE)) stop("add_amino_acid_site_column should wrap narrow x-axis labels.")
amino_axis_title_size <- g_amino_site_out[["amino_acid_site"]][["theme"]][["axis.title.x"]][["size"]]
if (abs(amino_axis_title_size - args_site_state[["font_size"]]) > 1e-9) stop("add_amino_acid_site_column should keep the standard x-axis title size.")
amino_site_built <- ggplot_build(g_amino_site_out[["amino_acid_site"]])
amino_tile_fill <- amino_site_built[["data"]][[2]][["fill"]]
if (!("#FF5005" %in% amino_tile_fill)) stop("add_amino_acid_site_column should use the ggmsa LETTER palette.")
invisible(amino_site_built)

# Posterior pies and observed tiles share the site's palette and keep the
# requested site order even when it differs from the FASTA column order.
read_selected <- read_site_state_alignment(site_state_fasta, c(5L, 1L, 9L, 5L))
expected_selected <- site_state_tidy[site_state_tidy$position %in% c(1L, 5L), , drop = FALSE]
rownames(expected_selected) <- NULL
stopifnot(identical(read_selected, expected_selected))
stopifnot(nrow(read_site_state_alignment(site_state_fasta, c(9L, 10L))) == 0L)
aa <- strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1L]]
posterior_fixture <- expand.grid(amino_acid = aa, site = c(5L, 1L), branch_id = 3L)
posterior_fixture$posterior <- ifelse(posterior_fixture$amino_acid == "F", 0.25,
                                    ifelse(posterior_fixture$amino_acid == "M", 0.75, 0))
site_tips <- data.frame(isTip = c(TRUE, TRUE, FALSE), label = c("g1", "g2", "n3"),
                       branch_id = 1:3, x = c(1, 1, 0.3), y = c(1, 2, 1.5))
point_size <- 1.2
posterior_event_plot <- ggplot(site_tips, aes(x=x, y=y)) + geom_blank() +
  geom_point(data=site_tips[!site_tips$isTip, ], shape=19, stroke=0.5, size=point_size)
site_with_pies <- add_site_state_column(
  list(tree = posterior_event_plot), modifyList(args_site_state, list(nodepoint_size=point_size)),
  read_selected, c(5L, 1L), posteriors = posterior_fixture
)
sector_fn <- getFromNamespace("treevis_posterior_sectors", "genegalleon.treevis")
sectors <- sector_fn(posterior_fixture, c(5L, 1L))
tile_data <- site_with_pies$site_state$layers[[2L]]$data
stopifnot(identical(as.integer(sectors$site), c(5L, 5L, 1L, 1L)),
          isTRUE(all.equal(sectors$end - sectors$start, rep(c(0.25, 0.75), 2))),
          identical(tile_data$position[tile_data$original_position == 5L], c(1L, 1L)))
posterior_grobs <- grob_descendants(ggplotGrob(site_with_pies$tree))
grob <- Filter(function(x) identical(x$name, "treevis-ancestral-site-sectors"), posterior_grobs)
outline <- Filter(function(x) identical(x$name, "treevis-ancestral-site-outlines"), posterior_grobs)[[1L]]
event <- Filter(function(x) inherits(x, "points"), posterior_grobs)[[1L]]
diameter <- 0.75 * (event$gp$fontsize + event$gp$lwd)
grid::pushViewport(grid::viewport(xscale=c(0, 1), yscale=c(0, 1)))
x <- grid::convertX(outline$x - event$x, "bigpts", valueOnly=TRUE)
y <- grid::convertY(outline$y - event$y, "bigpts", valueOnly=TRUE)
pie_diameter <- 2 * grid::convertWidth(outline$r, "bigpts", valueOnly=TRUE) + 0.75 * outline$gp$lwd
grid::popViewport()
stopifnot(isTRUE(all.equal(pie_diameter, diameter)), length(y) == 2L, all(abs(y) < 1e-8),
          isTRUE(all.equal(x, (diameter + 0.1 * 72 / 25.4) * c(1, 2))))
tile_palette <- site_with_pies$site_state$scales$get_scales("fill")$palette(0)
stopifnot(length(grob) == 1L, identical(grob[[1L]]$gp$fill, unname(tile_palette[sectors$amino_acid])))
stopifnot(inherits(try(sector_fn(posterior_fixture[-1L, ], c(5L, 1L)), silent=TRUE), "try-error"))
posterior_tip <- transform(posterior_fixture, branch_id=1L)
stopifnot(inherits(try(add_site_state_column(
  list(tree = ggplot(site_tips, aes(x=x, y=y)) + geom_blank()),
  args_site_state, read_selected, c(5L, 1L), posteriors=posterior_tip
), silent=TRUE), "try-error"))

# 3) get_df_trait: relative scaling should not produce Inf/NaN for all-zero rows.
b <- data.frame(
  so_event = c("L", "L"),
  node_name = c("n1", "n2"),
  expression_t1 = c(0, 0),
  expression_t2 = c(0, 5),
  stringsAsFactors = FALSE
)
trait <- get_df_trait(b, transform = "no", scale = "rel", trait_prefix = "expression_", negative2zero = TRUE)
if (any(is.infinite(as.matrix(trait)))) stop("get_df_trait generated Inf values.")
if (any(is.nan(as.matrix(trait)))) stop("get_df_trait generated NaN values.")

# 3b) get_df_trait: undefined logarithms should become missing values before
# replicate processing rather than reaching rkftools as non-finite values.
b_log <- data.frame(
  so_event = c("L", "L"),
  node_name = c("n1", "n2"),
  expression_A_rep1 = c(0, 1),
  expression_A_rep2 = c(0, 4),
  stringsAsFactors = FALSE
)
trait_log <- get_df_trait(b_log, transform = "log2", scale = "abs", trait_prefix = "expression_", negative2zero = TRUE)
if (any(!is.finite(as.matrix(trait_log)[!is.na(as.matrix(trait_log))]))) {
  stop("get_df_trait should replace non-finite transformed values with NA.")
}
trait_log_merged <- rkftools::merge_replicates(trait_log, "_")
if (!is.na(trait_log_merged["n1", "A"])) stop("Undefined logarithms should remain missing after replicate merging.")
if (abs(trait_log_merged["n2", "A"] - 1) > 1e-9) stop("Finite logarithms should be preserved during replicate merging.")

# 4) get_df_N: N-slice parser returns expected rows.
df_tip_n <- data.frame(
  promoter_N = c("1,3:5", "", NA),
  y = c(10, 20, 30),
  stringsAsFactors = FALSE
)
df_n <- get_df_N(df_tip_n)
if (nrow(df_n) != 2) stop("get_df_N returned unexpected number of rows.")
if (!all(colnames(df_n) == c("x_start", "x_end", "y_start", "y_end"))) stop("get_df_N column names are incorrect.")
df_tip_n_bad <- data.frame(
  promoter_N = c("bad,7:3,8:x,9"),
  y = c(5),
  stringsAsFactors = FALSE
)
df_n_bad <- get_df_N(df_tip_n_bad)
if (nrow(df_n_bad) != 2) stop("get_df_N should ignore malformed tokens and keep valid ones.")
if (!any(abs(df_n_bad$x_start - 2.5) < 1e-9 & abs(df_n_bad$x_end - 7.5) < 1e-9)) {
  stop("get_df_N should normalize reversed ranges (e.g., 7:3).")
}

# 4b) get_df_intron: semicolon is supported, and comma remains backward-compatible.
df_tip_intron <- data.frame(
  label = c("g1", "g2", "g3"),
  intron_positions = c("3;6;9", "12,15", ""),
  stringsAsFactors = FALSE
)
df_intron <- get_df_intron(df_tip_intron)
if (nrow(df_intron) != 5) stop("get_df_intron should parse both ';' and ',' delimited values.")
if (!all(c("x", "label") %in% colnames(df_intron))) stop("get_df_intron returned unexpected columns.")
expected_sites <- c(1, 2, 3, 4, 5)
if (!all(expected_sites %in% as.numeric(df_intron$x))) stop("get_df_intron should convert positions to codon sites.")

# 5) add_gene_cluster_membership: splits by intergenic distance and chromosome.
df_tip_cluster <- data.frame(
  so_event = rep("L", 8),
  taxon = c(rep("Sp one", 4), "Sp two", "Sp one", "Sp two", "Sp three"),
  chromosome = c("chr1", "chr1", "chr1", "chr2", "chr1", "chr1", "chr1", "chr1"),
  label = paste0("g", 1:8),
  start = c(100, 140, 1000, 50, 100, 1040, 140, 100),
  end = c(120, 160, 1020, 70, 120, 1060, 160, 120),
  tiplab_color = c(rep('#16A085', 4), '#E74C3C', '#16A085', '#E74C3C', '#333333'),
  stringsAsFactors = FALSE
)
clustered <- add_gene_cluster_membership(df_tip_cluster, max_bp_membership = 100)
cid <- setNames(as.character(clustered$cluster_membership), clustered$label)
if (!(cid[["g1"]] == cid[["g2"]])) stop("Nearby genes should share the same cluster_membership.")
if (cid[["g2"]] == cid[["g3"]]) stop("Distant genes should not share the same cluster_membership.")
if (cid[["g3"]] == cid[["g4"]]) stop("Different chromosomes should not share the same cluster_membership.")
if (cid[["g3"]] != cid[["g6"]] || cid[["g5"]] != cid[["g7"]]) {
  stop('Nearby genes within each species should share a cluster.')
}
df_tip_cluster$isTip <- TRUE
df_tip_cluster$y <- seq_len(nrow(df_tip_cluster))
cluster_plot <- add_cluster_membership_column(
  list(tree=list(data=df_tip_cluster)), list(font_size=6,margins=rep(0,4)),
  'cluster_membership', 100)$cluster_membership
species_line <- cluster_plot$layers[[2]]
if (!inherits(species_line$geom, 'GeomLine') ||
    !setequal(as.character(species_line$data$label), paste0('g',1:7)) ||
    length(unique(species_line$data$cluster_membership)) != 4 ||
    species_line$aes_params$colour != cluster_plot$layers[[3]]$aes_params$colour ||
    species_line$aes_params$linewidth != 0.2) {
  stop('Same-species circles should have a thin gray line across cluster boundaries.')
}
cluster_scale <- ggplot_build(cluster_plot)$plot$scales$get_scales('colour')
cluster_colors <- unname(cluster_scale$map(c(cid[['g1']],cid[['g3']],cid[['g5']])))
if (!identical(cluster_colors[c(1,3)], c('#16A085','#E74C3C')) ||
    cluster_colors[[2]] == cluster_colors[[1]]) {
  stop('Cluster colors should follow species label colors and vary within a species.')
}
cluster_variants <- getFromNamespace('treevis_cluster_color_variants', 'genegalleon.treevis')
if (length(unique(cluster_variants('black',3))) != 3 ||
    length(unique(cluster_variants('white',3))) != 3) {
  stop('Black and white species labels should also produce distinct cluster shades.')
}
# Real family plots can contain dozens of multi-gene clusters per species.
# Shades must not converge to repeated white/black or the singleton gray key.
for (base_color in c('black','white','#16A085','#b34d00')) {
  many_colors <- cluster_variants(base_color,62)
  singleton_rgb <- as.numeric(grDevices::col2rgb('gray90'))
  color_rgb <- grDevices::col2rgb(many_colors)
  contrast <- sqrt(colSums((color_rgb-singleton_rgb)^2))
  stopifnot(length(unique(tolower(many_colors))) == 62,
            !any(tolower(many_colors) == '#ffffff'), all(contrast > 25))
}

# Missing coordinates must remain blank rather than corrupt nearby clusters.
missing_cluster <- df_tip_cluster
missing_cluster$start[2] <- NA
missing_cluster$chromosome[4] <- NA
missing_cluster$taxon[8] <- NA
missing_result <- add_gene_cluster_membership(missing_cluster, 100)
stopifnot(all(missing_result$cluster_membership[c(2,4,8)] == ''),
          missing_result$cluster_membership[3] == missing_result$cluster_membership[6])

# Nested intervals must not manufacture a gap inside an overlapping cluster.
# Reversed coordinates and input order must leave the interval partition intact.
nested_cluster <- data.frame(
  so_event='L', taxon='Sp one', chromosome='chr1',
  label=c('long','nested','overlap','boundary','far'),
  start=c(100,200,900,1100,1301), end=c(1000,250,950,1200,1400))
nested_result <- add_gene_cluster_membership(nested_cluster,100)
stopifnot(length(unique(nested_result$cluster_membership[1:4])) == 1L,
          nested_result$cluster_membership[4] != nested_result$cluster_membership[5])
reversed_cluster <- nested_cluster[c(5,3,1,4,2),]
reversed_cluster[c('start','end')] <- reversed_cluster[c('end','start')]
reversed_result <- add_gene_cluster_membership(reversed_cluster,100)
stopifnot(identical(nested_result$cluster_membership,
                   reversed_result$cluster_membership[match(nested_result$label,reversed_result$label)]))

# 6) add_complete_overlap_groups: fully overlapping motifs are merged.
df_fimo_overlap <- data.frame(
  label = c("geneA", "geneA", "geneB", "geneB"),
  start = c(10, 12, 20, 22),
  end = c(30, 28, 40, 38),
  motif_altid = c("M1", "M2", "M1", "M2"),
  stringsAsFactors = FALSE
)
merged <- add_complete_overlap_groups(df_fimo_overlap, "motif_altid")
merged_ids <- unique(as.character(merged$motif_altid))
if (length(merged_ids) != 1) stop("Completely overlapping motifs should be merged into one ID.")

# 7) add_pointplot_column: multi-char replicate separator is handled correctly.
g_tree_min <- list(
  data = data.frame(
    isTip = c(TRUE, TRUE),
    label = c("g1", "g2"),
    y = c(1, 2),
    tiplab_color = c("black", "black"),
    stringsAsFactors = FALSE
  )
)
g_in <- list(tree = g_tree_min)
args_pp <- list(
  font_size = 6,
  trait_axis_label = "Expression",
  trait_point_size = 1,
  trait_colors = c("#000000"),
  margins = c(0.01, 0, 0.01, 0)
)
df_trait_pp <- data.frame(
  "A__rep1" = c(1, 2),
  "A__rep2" = c(3, 4),
  row.names = c("g1", "g2")
)
g_pp <- add_pointplot_column(g_in, args_pp, df_trait_pp, replicate_sep = "__")
pp_groups <- unique(as.character(g_pp$pointplot$data$group))
if (!(length(pp_groups) == 1 && pp_groups[1] == "A")) stop("add_pointplot_column failed to strip multi-char replicate suffix.")

# 8) add_fimo_column: NA fimo_start should be skipped safely.
g_fimo_in <- list(
  tree = list(
    data = data.frame(
      isTip = c(TRUE),
      label = c("g1"),
      y = c(1),
      fimo_start = c(NA),
      fimo_end = c(NA),
      fimo_strand = c(NA),
      fimo_alt_id = c(NA),
      fimo_qvalue = c(NA),
      promoter_available = c("Y"),
      promoter_N = c(""),
      stringsAsFactors = FALSE
    )
  )
)
g_fimo_out <- add_fimo_column(g_fimo_in, list(font_size = 6, margins = c(0, 0, 0, 0)), qname = "fimo", xmax = 100, qvalue = 0.01)
if ("fimo" %in% names(g_fimo_out)) stop("add_fimo_column should not add panel when all FIMO entries are NA.")

# 8b) add_fimo_column: entries failing qvalue cutoff should not add panel.
g_fimo_cutoff_in <- list(
  tree = list(
    data = data.frame(
      isTip = c(TRUE),
      label = c("g1"),
      y = c(1),
      fimo_start = c("10"),
      fimo_end = c("14"),
      fimo_strand = c("+"),
      fimo_alt_id = c("M1"),
      fimo_qvalue = c("0.5"),
      promoter_available = c("Y"),
      promoter_N = c(""),
      stringsAsFactors = FALSE
    )
  )
)
g_fimo_cutoff_out <- add_fimo_column(g_fimo_cutoff_in, list(font_size = 6, margins = c(0, 0, 0, 0)), qname = "fimo", xmax = 100, qvalue = 0.01)
if ("fimo" %in% names(g_fimo_cutoff_out)) stop("add_fimo_column should not add panel when all FIMO entries fail qvalue cutoff.")

# 8c) add_fimo_column: when polygon data are empty, panel should still be created safely.
g_fimo_poly_empty_in <- list(
  tree = list(
    data = data.frame(
      isTip = c(TRUE),
      label = c("g1"),
      y = c(1),
      fimo_start = c("10"),
      fimo_end = c("14"),
      fimo_strand = c("+"),
      fimo_alt_id = c("M1"),
      fimo_qvalue = c("0.0001"),
      promoter_available = c("Y"),
      promoter_N = c(""),
      stringsAsFactors = FALSE
    )
  )
)
g_fimo_poly_empty_out <- add_fimo_column(g_fimo_poly_empty_in, list(font_size = 6, margins = c(0, 0, 0, 0)), qname = "fimo", xmax = 100, qvalue = 0.01)
if (!("fimo" %in% names(g_fimo_poly_empty_out))) stop("add_fimo_column should create panel even when polygon data are empty.")

# 8d) add_amino_acid_site_column: empty site lists should be a no-op.
g_amino_empty_in <- list(tree = "unchanged")
g_amino_empty_out <- add_amino_acid_site_column(g_amino_empty_in, list(font_size = 6, margins = c(0, 0, 0, 0)), data.frame(), integer(0))
if (!identical(g_amino_empty_out, g_amino_empty_in)) stop("add_amino_acid_site_column should no-op on empty site lists.")
g_amino_na_out <- add_amino_acid_site_column(g_amino_empty_in, list(font_size = 6, margins = c(0, 0, 0, 0)), data.frame(), NA_integer_)
if (!identical(g_amino_na_out, g_amino_empty_in)) stop("add_amino_acid_site_column should no-op on NA-only site lists.")

# 8e) add_heatmap_column: optional fill label is retained.
g_heatmap_in <- list(
  tree = list(
    data = data.frame(
      isTip = c(TRUE, TRUE),
      label = c("g1", "g2"),
      y = c(1, 2),
      tiplab_color = c("black", "black"),
      stringsAsFactors = FALSE
    )
  )
)
args_heat <- list(font_size = 6, margins = c(0, 0, 0, 0))
df_trait_heat <- data.frame(hgt_Cand = c(1, 0), row.names = c("g1", "g2"))
g_heatmap_out <- add_heatmap_column(g_heatmap_in, args_heat, df_trait_heat, fill_label = "HGT evidence")
if (g_heatmap_out$heatmap$labels$fill != "HGT evidence") stop("add_heatmap_column should retain the requested fill label.")

# 8ea) Independently named heatmaps coexist; only expression uses square tiles.
df_trait_expression <- data.frame(expression = c(2, 4), row.names = c("g1", "g2"))
g_multi_heatmap <- add_heatmap_column(
  g_heatmap_in,
  args_heat,
  df_trait_expression,
  fill_label = "Expression",
  gname = "heatmap,expression_"
)
g_multi_heatmap <- add_heatmap_column(
  g_multi_heatmap,
  args_heat,
  df_trait_heat,
  fill_label = "HGT evidence",
  gname = "heatmap,hgt_"
)
if (!all(c("heatmap,expression_", "heatmap,hgt_") %in% names(g_multi_heatmap))) {
  stop("Independently named heatmaps should coexist in the plot list.")
}
if (g_multi_heatmap[["heatmap,expression_"]]$labels$fill != "Expression") {
  stop("The expression heatmap should not be overwritten by a later heatmap.")
}
if (g_multi_heatmap[["heatmap,hgt_"]]$labels$fill != "HGT evidence") {
  stop("The HGT heatmap should retain its fill label.")
}
stopifnot(isTRUE(attr(g_multi_heatmap[["heatmap,expression_"]], 'treevis_square_tiles')),
          !isTRUE(attr(g_multi_heatmap[["heatmap,hgt_"]], 'treevis_square_tiles')))
multi_heatmap_widths <- get_rel_widths(g_multi_heatmap, "")
if (abs(unname(multi_heatmap_widths[["heatmap,expression_"]]) - 0.2) > 1e-9 ||
    abs(unname(multi_heatmap_widths[["heatmap,hgt_"]]) - 0.2) > 1e-9) {
  stop("Dynamically named heatmaps should retain the standard heatmap width.")
}

# 8f) add_text_column: values are truncated and panel is created.
g_text_in <- list(
  tree = list(
    data = data.frame(
      isTip = c(TRUE, TRUE),
      label = c("g1", "g2"),
      y = c(1, 2),
      tiplab_color = c("black", "black"),
      besthit = c("Escherichia coli strain K12", "Bacillus subtilis"),
      stringsAsFactors = FALSE
    )
  )
)
args_text <- list(font_size = 6, font_size_factor = 0.352777778, margins = c(0, 0, 0, 0))
g_text_out <- add_text_column(g_text_in, args_text, "text,besthit,Best hit", "besthit", "Best hit", 12)
if (!("text,besthit,Best hit" %in% names(g_text_out))) stop("add_text_column should create a text panel.")
if (!any(grepl("\\.\\.\\.$", g_text_out[["text,besthit,Best hit"]]$data$plot_value))) stop("add_text_column should truncate long values.")

# 8f2) add_categorical_column: categorical tiles should render missing values with fallback labels.
g_cat_in <- list(
  tree = list(
    data = data.frame(
      isTip = c(TRUE, TRUE),
      label = c("g1", "g2"),
      y = c(1, 2),
      tiplab_color = c("black", "black"),
      besthit_lca_rank_display = c("best_blast_hit", ""),
      stringsAsFactors = FALSE
    )
  )
)
g_cat_out <- add_categorical_column(
  g_cat_in,
  list(font_size = 6, margins = c(0, 0, 0, 0)),
  "categorical,besthit_lca_rank_display,Hit LCA",
  "besthit_lca_rank_display",
  "Hit LCA",
  "-"
)
if (!("categorical,besthit_lca_rank_display,Hit LCA" %in% names(g_cat_out))) stop("add_categorical_column should create a categorical panel.")
if (!("Best hit" %in% levels(g_cat_out[["categorical,besthit_lca_rank_display,Hit LCA"]]$data$plot_value))) stop("add_categorical_column should label legacy best_blast_hit values as Best hit.")

# 8g) add_meme_column: MEME XML motifs are parsed into a summary panel.
meme_xml <- tempfile(fileext = ".xml")
writeLines(
  c(
    "<MEME>",
    "  <motifs>",
    "    <motif id=\"motif_1\" name=\"MotifAlpha\" alt=\"TF_ALPHA\" width=\"10\" sites=\"5\" e_value=\"1e-6\"/>",
    "    <motif id=\"motif_2\" name=\"MotifBeta\" width=\"8\" sites=\"3\" e_value=\"2e-4\"/>",
    "  </motifs>",
    "</MEME>"
  ),
  meme_xml
)
g_meme_out <- add_meme_column(g_in, args_text, path_meme = meme_xml, max_motif = 8)
if (!("meme" %in% names(g_meme_out))) stop("add_meme_column should create a MEME panel when motifs are present.")
if (!any(grepl("TF_ALPHA", g_meme_out[["meme"]]$data$label, fixed = TRUE))) stop("add_meme_column should prefer motif alt/name labels from MEME XML.")

# 8d) add_fimo_column: ncpu path should be equivalent to serial output.
g_fimo_parallel_in <- list(
  tree = list(
    data = data.frame(
      isTip = c(TRUE, TRUE),
      label = c("g1", "g2"),
      y = c(1, 2),
      fimo_start = c("10;20", "12"),
      fimo_end = c("14;24", "16"),
      fimo_strand = c("+;+", "-"),
      fimo_alt_id = c("M1;M2", "M1"),
      fimo_qvalue = c("0.0001;0.0002", "0.0003"),
      promoter_available = c("Y", "Y"),
      promoter_N = c("", ""),
      stringsAsFactors = FALSE
    )
  )
)
fimo_args <- list(font_size = 6, margins = c(0, 0, 0, 0))
g_fimo_serial <- add_fimo_column(g_fimo_parallel_in, fimo_args, qname = "fimo", xmax = 100, qvalue = 0.01, ncpu = 1)
g_fimo_parallel <- add_fimo_column(g_fimo_parallel_in, fimo_args, qname = "fimo", xmax = 100, qvalue = 0.01, ncpu = 2)
if (!("fimo" %in% names(g_fimo_serial))) stop("add_fimo_column serial path did not create a panel.")
if (!("fimo" %in% names(g_fimo_parallel))) stop("add_fimo_column parallel path did not create a panel.")
serial_df <- g_fimo_serial$fimo$data[, c("label", "start", "end", "strand", "motif_altid", "count")]
parallel_df <- g_fimo_parallel$fimo$data[, c("label", "start", "end", "strand", "motif_altid", "count")]
serial_df$motif_altid <- as.character(serial_df$motif_altid)
parallel_df$motif_altid <- as.character(parallel_df$motif_altid)
serial_df <- serial_df[order(serial_df$label, serial_df$start, serial_df$end, serial_df$motif_altid), ]
parallel_df <- parallel_df[order(parallel_df$label, parallel_df$start, parallel_df$end, parallel_df$motif_altid), ]
rownames(serial_df) <- NULL
rownames(parallel_df) <- NULL
if (!isTRUE(all.equal(serial_df, parallel_df, check.attributes = FALSE))) {
  stop("add_fimo_column parallel path output differs from serial output.")
}

# 8e) add_fimo_column: semicolon-delimited tokens with spaces should be trimmed safely.
g_fimo_spaces_in <- list(
  tree = list(
    data = data.frame(
      isTip = c(TRUE),
      label = c("g1"),
      y = c(1),
      fimo_start = c("10; 20"),
      fimo_end = c("14; 24"),
      fimo_strand = c("+; -"),
      fimo_alt_id = c("M1; M2"),
      fimo_qvalue = c("0.0001; 0.2"),
      promoter_available = c("Y"),
      promoter_N = c(""),
      stringsAsFactors = FALSE
    )
  )
)
g_fimo_spaces_out <- add_fimo_column(g_fimo_spaces_in, fimo_args, qname = "fimo", xmax = 100, qvalue = 0.01, ncpu = 1)
if (!("fimo" %in% names(g_fimo_spaces_out))) stop("add_fimo_column should parse spaced semicolon-delimited tokens.")
motif_vals_spaces <- as.character(g_fimo_spaces_out$fimo$data$motif_altid)
if (!(length(motif_vals_spaces) == 1 && !grepl("\\s", motif_vals_spaces[1]))) {
  stop("add_fimo_column should trim spaces and apply qvalue cutoff correctly.")
}

# 9) add_pointplot_column: all-NA values should return without adding panel.
df_trait_na <- data.frame(
  "A__rep1" = c(NA_real_, NA_real_),
  "A__rep2" = c(NA_real_, NA_real_),
  row.names = c("g1", "g2")
)
g_pp_na <- add_pointplot_column(g_in, args_pp, df_trait_na, replicate_sep = "__")
if ("pointplot" %in% names(g_pp_na)) stop("add_pointplot_column should skip panel when all values are NA.")

# 10) add_heatmap_column: all-NA values should return without adding panel.
args_hm <- list(
  font_size = 6,
  margins = c(0.01, 0, 0.01, 0),
  panel1 = "tree,bl_rooted,support_unrooted,species,L"
)
g_hm_na <- add_heatmap_column(g_in, args_hm, df_trait_na)
if ("heatmap" %in% names(g_hm_na)) stop("add_heatmap_column should skip panel when all values are NA.")

# 10b) stat_branch2tree_plot: missing optional traits should skip their panels,
# while non-empty replicated traits should still render successfully.
run_tree_plot_trait_case <- function(include_expression, heatmap_transform = "no", include_pies = FALSE) {
  test_file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(test_file_arg) != 1L) stop("Unable to locate test_treevis_main.R for the tree-plot integration test.")
  test_file <- normalizePath(sub("^--file=", "", test_file_arg[[1]]), mustWork = TRUE)
  repo_root <- normalizePath(file.path(dirname(test_file), "..", ".."), mustWork = TRUE)
  plot_script <- file.path(repo_root, "workflow", "support", "stat_branch2tree_plot.r")

  b_plot <- data.frame(
    branch_id = c(4L, 2L, 0L, 1L, 3L),
    parent = c(-999L, 4L, 2L, 2L, 4L),
    sister = c(-999L, 3L, 1L, 0L, 2L),
    child1 = c(2L, 0L, NA, NA, NA),
    child2 = c(3L, 1L, NA, NA, NA),
    node_name = c("root", "n4", "g1", "g2", "g3"),
    bl_rooted = c(0, 1, 1, 1, 2),
    so_event = c("S", "S", "L", "L", "L"),
    so_event_parent = rep("S", 5),
    stringsAsFactors = FALSE
  )
  if (include_expression) {
    b_plot[["expression_A_rep1"]] <- c(NA, NA, 0, 2, 3)
    b_plot[["expression_A_rep2"]] <- c(NA, NA, 0, 4, 5)
  }

  case_dir <- tempfile(if (include_expression) "treevis-traits-" else "treevis-empty-traits-")
  dir.create(case_dir)
  stat_branch <- file.path(case_dir, "stat_branch.tsv")
  write.table(b_plot, stat_branch, sep = "\t", row.names = FALSE, quote = FALSE)

  old_wd <- setwd(case_dir)
  on.exit(setwd(old_wd), add = TRUE)
  command_args <- c(
    plot_script,
    paste0("--stat_branch=", stat_branch),
    "--max_delta_intron_present=-0.5",
    "--panel_widths_mm=tree:60",
    "--panel1=tree,bl_rooted,no,no,L",
    paste0("--panel2=heatmap,", heatmap_transform, ",abs,_,expression_"),
    "--panel3=pointplot,no,rel,_,expression_",
    "--show_branch_id=no",
    "--event_method=species_overlap",
    "--species_color_table=PLACEHOLDER",
    "--pie_chart_value_transformation=identity",
    "--long_branch_display=no"
  )
  if (include_pies) {
    writeLines(c(">g1", "FAAAQ", ">g2", "QAAAF", ">g3", "MAAAC"), "sites.fa")
    posterior <- transform(posterior_fixture, branch_id = 2L)
    write.table(posterior, "posterior.tsv", sep="\t", quote=FALSE, row.names=FALSE)
    command_args <- c(command_args, "--panel4=site_state,aa_sites,5:1,sites.fa,Residues,posterior.tsv")
  }
  output <- suppressWarnings(system2("Rscript", command_args, stdout = TRUE, stderr = TRUE))
  status <- attr(output, "status")
  if (is.null(status)) status <- 0L
  if (status != 0L) {
    stop(
      "stat_branch2tree_plot.r failed for include_expression=", include_expression,
      ", heatmap_transform=", heatmap_transform, ":\n", paste(output, collapse = "\n")
    )
  }
  output_pdf <- file.path(case_dir, "stat_branch2tree_plot.pdf")
  if (!file.exists(output_pdf) || is.na(file.info(output_pdf)$size) || file.info(output_pdf)$size == 0L) {
    stop("stat_branch2tree_plot.r did not create a non-empty PDF for include_expression=", include_expression, ".")
  }
  if (!include_expression) {
    output_text <- paste(output, collapse = "\n")
    if (!grepl("Trait columns not found in the stat_branch table", output_text, fixed = TRUE)) {
      stop("The empty-trait integration test did not exercise the missing-trait path.")
    }
    if (!grepl("Heatmap panel will not be added", output_text, fixed = TRUE)) {
      stop("The empty-trait integration test did not skip the heatmap panel.")
    }
    if (!grepl("Pointplot panel will not be added", output_text, fixed = TRUE)) {
      stop("The empty-trait integration test did not skip the pointplot panel.")
    }
  }
}

run_tree_plot_trait_case(include_expression = FALSE)
run_tree_plot_trait_case(include_expression = TRUE)
run_tree_plot_trait_case(include_expression = TRUE, heatmap_transform = "log2", include_pies = TRUE)

# Plot input reuse must preserve parsed values, reject changed sources and keep
# a missing optional file optional. Evaluate just the actual reader definitions.
test_file_arg <- grep('^--file=', commandArgs(), value=TRUE)
repo_root <- normalizePath(file.path(dirname(sub('^--file=', '', test_file_arg[[1]])), '..', '..'), mustWork=TRUE)
plot_script <- file.path(repo_root, 'workflow/support/stat_branch2tree_plot.r')
reader_env <- new.env(parent=globalenv())
for (expr in parse(plot_script)) {
  if (is.call(expr) && is.symbol(expr[[1]]) && as.character(expr[[1]]) %in% c('=', '<-') &&
      is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% c('plot_input_cache', 'plot_input_signature', 'read_plot_input',
                                                          'place_tree_legend', 'measure_tree_legend_height_mm')) {
    eval(expr, envir=reader_env)
  }
}
# The public driver keeps ordinary/focused tree guides outside the data panel
# and grows the page by their actual physical height, preserving leaf density.
outside_height_mm <- function(plot) {
  gt <- ggplotGrob(plot)
  panel <- gt$layout[gt$layout$name == 'panel', , drop=FALSE]
  rows <- setdiff(seq_along(gt$heights), seq.int(panel$t, panel$b))
  sum(grid::convertHeight(gt$heights[rows], 'mm', valueOnly=TRUE))
}
for (plot in list(event_plot, focused_legend_plot)) {
  inside <- plot + theme(legend.position='inside', legend.position.inside=c(0, 1),
                         legend.justification=c(0, 1))
  outside <- reader_env$place_tree_legend(inside)
  stopifnot(identical(outside$theme$legend.position, 'top'),
            identical(outside$theme$legend.justification, 'left'),
            identical(outside$theme$legend.box, 'vertical'))
  stopifnot(!is.null(cowplot::get_legend(outside, legend='top')),
            is.null(cowplot::get_legend(outside, legend='inside')))
  legend_height <- reader_env$measure_tree_legend_height_mm(outside)
  before_panel_height <- 76.2 - outside_height_mm(inside)
  after_panel_height <- 76.2 + legend_height - outside_height_mm(outside)
  stopifnot(abs(before_panel_height - after_panel_height) < 1e-7,
            identical(ggplot_build(inside)$data, ggplot_build(outside)$data))
}
empty_legend_plot <- reader_env$place_tree_legend(ggplot() + geom_blank())
stopifnot(identical(reader_env$measure_tree_legend_height_mm(empty_legend_plot), 0))
reader_dir <- tempfile('treevis-reader-')
dir.create(reader_dir)
domain_file <- file.path(reader_dir, 'domain.tsv')
writeLines(c('qacc\tsacc\tqstart\tqend', 'g1\tPF0001\t1\t2'), domain_file)
domain_reads <- 0L
reader_env$read.table <- function(...) {
  domain_reads <<- domain_reads + 1L
  utils::read.table(...)
}
final_map <- file.path(reader_dir, 'OG.columns.tsv')
writeLines(c("original_position\tfinal_position", "1\t1", "2\t", "3\t2"), final_map)
stopifnot(identical(reader_env$read_plot_input(final_map, 'clipkit_mask'), c(TRUE, FALSE, TRUE)))
bad_map <- file.path(reader_dir, 'invalid.columns.tsv')
writeLines(c("original_position\tfinal_position", "1\t1", "2\t3"), bad_map)
stopifnot(inherits(try(reader_env$read_plot_input(bad_map, 'clipkit_mask'), silent=TRUE), 'try-error'))
domain_first <- reader_env$read_plot_input(domain_file, 'domain')
domain_second <- reader_env$read_plot_input(domain_file, 'domain')
stopifnot(identical(domain_first, domain_second), domain_reads == 1L)
fasta_file <- file.path(reader_dir, 'alignment.fa')
writeLines(c('>g1', 'ACGTACGT', '>g2', 'ACGTTCGT'), fasta_file)
stopifnot(identical(reader_env$read_plot_input(fasta_file, 'alignment'), ape::read.FASTA(fasta_file, type='DNA')))
stopifnot(identical(reader_env$read_plot_input(fasta_file, 'alignment'), ape::read.FASTA(fasta_file, type='DNA')))
stopifnot(is.null(reader_env$read_plot_input(file.path(reader_dir, 'absent.tsv'), 'domain')))
writeLines(c('qacc\tsacc\tqstart\tqend', 'g1\tPF0001\t1\t200'), domain_file)
changed <- try(reader_env$read_plot_input(domain_file, 'domain'), silent=TRUE)
stopifnot(inherits(changed, 'try-error'), grepl('changed during rendering', as.character(changed)))
profile_file <- file.path(reader_dir, 'missing-ggimage.Rprofile')
writeLines(".libPaths <- function(...) character()", profile_file)
missing_dependency <- suppressWarnings(system2('Rscript', shQuote(plot_script),
  env=c('GG_TREE_PLOT_CHECK_GGIMAGE=1', paste0('R_PROFILE_USER=', shQuote(profile_file))), stdout=TRUE, stderr=TRUE))
stopifnot(identical(attr(missing_dependency, 'status'), 42L))
stopifnot(any(grepl('ggimage package is unavailable', missing_dependency, fixed=TRUE)))
unlink(reader_dir, recursive=TRUE)

# 11) enhance_branch_table: one subroot support should be masked.
b_min <- data.frame(
  branch_id = c(3, 1, 2),
  parent = c(-999, 3, 3),
  child1 = c(1, NA, NA),
  child2 = c(2, NA, NA),
  so_event_parent = c("S", "D", "S"),
  support_unrooted = c(100, 95, 90),
  node_name = c("n3", "n1", "n2"),
  stringsAsFactors = FALSE
)
enhanced <- enhance_branch_table(
  b_min,
  args = list(max_delta_intron_present = -0.5),
  event_method = "species_overlap"
)
subroot_support <- enhanced[enhanced$parent == 3, "support_unrooted"]
if (sum(is.na(subroot_support)) != 1) stop("enhance_branch_table should mask support for one subroot branch.")

# 12) get_df_protein_backbone: invalid coordinates are ignored safely.
df_rps_backbone <- data.frame(
  qacc = c("q1", "q1", "q2"),
  qlen = c("10", "10", "bad"),
  qstart = c(2, -5, 1),
  qend = c(4, 100, 3),
  stringsAsFactors = FALSE
)
pb_seg <- get_df_protein_backbone(df_rps_backbone, mode = "segmented")
if (!all(c("x", "xend", "label") %in% colnames(pb_seg))) stop("get_df_protein_backbone(segmented) returned unexpected columns.")
pb_one <- get_df_protein_backbone(df_rps_backbone, mode = "one_line")
if (!all(pb_one$label %in% c("q1"))) stop("get_df_protein_backbone(one_line) should skip invalid qlen rows.")
df_rps_backbone_tail <- data.frame(
  qacc = c("q1", "q1"),
  qlen = c("10", "10"),
  qstart = c(2, 8),
  qend = c(4, 9),
  stringsAsFactors = FALSE
)
pb_tail <- get_df_protein_backbone(df_rps_backbone_tail, mode = "segmented")
if (!(nrow(pb_tail) == 3 && any(pb_tail$x == 9 & pb_tail$xend == 10))) {
  stop("get_df_protein_backbone(segmented) should keep trailing non-domain segment.")
}

# 13) get_df_domain: malformed rows should not crash and should return valid schema.
df_rps_domain <- data.frame(
  qacc = c("q1", "q1", "q2"),
  qlen = c("10", "10", "0"),
  qstart = c(2, "bad", 1),
  qend = c(4, 6, 3),
  ymin = c(1, 1, 2),
  ymax = c(2, 2, 3),
  sacc = c("D1", "D2", "D3"),
  stringsAsFactors = FALSE
)
dom <- get_df_domain(df_rps_domain)
if (!all(c("xmin", "xmax", "ymin", "ymax", "sacc", "label") %in% colnames(dom))) stop("get_df_domain returned unexpected columns.")

# 14) get_df_clade + split_nested_clade: grouping and nested split are stable.
df_nearest <- data.frame(
  query = c("A_1", "A_2", "A_3", "A_4"),
  nearests = c("SPX_g1", "SPX_g1", "SPX_g2", "SPX_g2"),
  y = c(1, 2, 3, 4),
  stringsAsFactors = FALSE
)
clade <- get_df_clade(df_nearest, ortholog_prefix = "SPX_")
if (nrow(clade) != 2) stop("get_df_clade should create two grouped clades.")
if (!treevis_label_matches_ortholog_prefix("Species_a_gene1", "Species_a_")) {
  stop("treevis_label_matches_ortholog_prefix should match the exact species label.")
}
if (treevis_label_matches_ortholog_prefix("Species_a_subsp_x_gene1", "Species_a_")) {
  stop("treevis_label_matches_ortholog_prefix should not match a longer species label.")
}
if (!treevis_label_matches_ortholog_prefix("Cenchrus_americanus_x_Cenchrus_purpureus_gene1", "Cenchrus_americanus_x_Cenchrus_purpureus_")) {
  stop("treevis_label_matches_ortholog_prefix should match hybrid binomial species labels.")
}
if (treevis_label_matches_ortholog_prefix("Cenchrus_americanus_x_Cenchrus_purpureus_gene1", "Cenchrus_americanus_")) {
  stop("treevis_label_matches_ortholog_prefix should not shorten hybrid binomial species labels.")
}
if (treevis_strip_ortholog_prefix("Species_a_gene1", "Species_a_") != "gene1") {
  stop("treevis_strip_ortholog_prefix should strip the exact species prefix.")
}
if (treevis_strip_ortholog_prefix("Species_a_gene1\nSpecies_a_gene2", "Species_a_") != "gene1\ngene2") {
  stop("treevis_strip_ortholog_prefix should strip every line in a multiline label.")
}
df_nested <- data.frame(
  nearests = c("x", "y"),
  ymin = c(1, 2),
  ymid = c(5, 3),
  ymax = c(9, 4),
  is_self = c(FALSE, TRUE),
  num_line = c(8, 2),
  num_label = c(1, 1),
  stringsAsFactors = FALSE
)
split_out <- split_nested_clade(df_nested, margin = 0.3)
if (nrow(split_out) < 2) stop("split_nested_clade should preserve/split nested rows, not drop all.")

# 15) merge_overlap_group: contiguous overlaps are grouped, separated intervals split.
df_merge <- data.frame(
  label = c("g1", "g1", "g1"),
  motif_altid = c("M1", "M1", "M1"),
  start = c(1, 3, 20),
  end = c(4, 5, 25),
  strand = c("+", "+", "+"),
  y = c(1, 1, 1),
  stringsAsFactors = FALSE
)
mg <- merge_overlap_group(df_merge, merge_level = "TF")
if (nrow(mg) != 2) stop("merge_overlap_group should split non-overlapping motif blocks.")

# 16) get_df_polygon: should return polygons for simple two-gene motif chain.
df_poly_in <- data.frame(
  motif_altid = c("M1", "M1"),
  label = c("g1", "g2"),
  y = c(1, 2),
  ymin = c(1, 2),
  ymax = c(1.3, 2.3),
  start = c(10, 12),
  end = c(14, 16),
  stringsAsFactors = FALSE
)
poly <- get_df_polygon(df_poly_in, min_count = 1, max_count = Inf, multiple_connection = "align_from_tss")
if (nrow(poly) == 0) stop("get_df_polygon should emit polygon rows for connected motifs.")
if (!all(c("x", "y", "polygon_id", "motif_altid", "alpha_value") %in% colnames(poly))) {
  stop("get_df_polygon returned unexpected schema.")
}

# 17) get_df_polygon: empty after filtering should return empty schema safely.
poly_empty <- get_df_polygon(df_poly_in, min_count = 999, max_count = Inf, multiple_connection = "align_from_tss")
if (nrow(poly_empty) != 0) stop("get_df_polygon should return empty output when nothing passes min_count.")
if (!all(c("x", "y", "polygon_id", "motif_altid", "alpha_value") %in% colnames(poly_empty))) {
  stop("get_df_polygon empty output schema is incorrect.")
}

# 18) merge_tip_trait: preserves row order and joins by label.
df_tip_mt <- data.frame(label = c("g2", "g1"), y = c(2, 1), stringsAsFactors = FALSE)
df_trait_mt <- data.frame(v = c(10, 20), row.names = c("g1", "g2"))
mt <- merge_tip_trait(df_tip_mt, df_trait_mt)
if (!all(mt$label == c("g2", "g1"))) stop("merge_tip_trait should preserve df_tip row order.")
if (!all(mt$v == c(20, 10))) stop("merge_tip_trait joined values are incorrect.")

# 19) get_line_coordinate: returns valid chains and pairwise lines.
g_line <- list(data = data.frame(
  branch_id = c(1, 2, 3),
  branch = c(0.1, 0.2, 0.3),
  y = c(3, 2, 1),
  stringsAsFactors = FALSE
))
lc_chain <- get_line_coordinate(g_line, c(1, 2, 3), jitter = FALSE, pairwise = FALSE)
if (nrow(lc_chain) != 2) stop("get_line_coordinate(pairwise=FALSE) should return n-1 segments.")
lc_pair <- get_line_coordinate(g_line, c(1, 2, 3), pairwise = TRUE)
if (nrow(lc_pair) != 3) stop("get_line_coordinate(pairwise=TRUE) should return nC2 segments.")

# 20) propagate_tiplab_colors_to_internal_branches: paints only all-colored clades.
gtree_col <- list(data = data.frame(
  node = c(1, 2, 3),
  parent = c(3, 3, NA),
  isTip = c(TRUE, TRUE, FALSE),
  branch_color = c("red", "red", "black"),
  x = c(1, 1, 0),
  stringsAsFactors = FALSE
))
gtree_col2 <- propagate_tiplab_colors_to_internal_branches(gtree_col, tree = NULL)
internal_col <- gtree_col2$data$branch_color[gtree_col2$data$isTip == FALSE]
if (!(length(internal_col) == 1 && internal_col == "red")) stop("Internal branch color propagation failed.")
gtree_mixed_col <- list(data = data.frame(
  node = c(1, 2, 3),
  parent = c(3, 3, NA),
  isTip = c(TRUE, TRUE, FALSE),
  branch_color = c("red", "black", "black"),
  x = c(1, 1, 0),
  stringsAsFactors = FALSE
))
gtree_mixed_col2 <- propagate_tiplab_colors_to_internal_branches(gtree_mixed_col, tree = NULL)
mixed_internal_col <- gtree_mixed_col2$data$branch_color[gtree_mixed_col2$data$isTip == FALSE]
if (!(length(mixed_internal_col) == 1 && mixed_internal_col == "black")) stop("Internal branch color should not propagate across mixed foreground/background descendants.")

# 21) get_df_polygon: NA y rows should be ignored without crashing.
df_poly_na <- data.frame(
  motif_altid = c("M1", "M1", "M1"),
  label = c("g1", "g2", "g3"),
  y = c(1, NA, 3),
  ymin = c(1, NA, 3),
  ymax = c(1.3, NA, 3.3),
  start = c(10, 20, 30),
  end = c(14, 24, 34),
  stringsAsFactors = FALSE
)
poly_na <- get_df_polygon(df_poly_na, min_count = 1, max_count = Inf, multiple_connection = "align_from_tss")
if (!all(c("x", "y", "polygon_id", "motif_altid", "alpha_value") %in% colnames(poly_na))) {
  stop("get_df_polygon NA-y handling returned unexpected schema.")
}

# 23) add_motif_colors: NA-only motif IDs should be handled without size mismatch errors.
df_color_na <- data.frame(motif_altid = NA_character_, stringsAsFactors = FALSE)
colored_na <- add_motif_colors(df_color_na, min_count = 2)
if (!all(c("count", "color_id") %in% colnames(colored_na))) stop("add_motif_colors should append count/color_id columns.")
if (!is.na(colored_na$count[1])) stop("add_motif_colors should keep NA count for NA motif IDs.")
df_overlap_naid <- data.frame(
  label = c("g1", "g2"),
  start = c(10, 20),
  end = c(15, 25),
  motif_altid = c(NA_character_, "M1"),
  stringsAsFactors = FALSE
)
overlap_naid <- add_complete_overlap_groups(df_overlap_naid, "motif_altid")
if (!is.na(overlap_naid$motif_altid[1])) stop("add_complete_overlap_groups should keep NA motif IDs as NA.")

# 24) merge_overlap_group: transitive overlap chain should stay in one group.
df_merge_chain <- data.frame(
  label = c("g1", "g1", "g1"),
  motif_altid = c("M1", "M1", "M1"),
  start = c(1, 2, 9),
  end = c(10, 3, 11),
  strand = c("+", "+", "+"),
  y = c(1, 1, 1),
  stringsAsFactors = FALSE
)
mg_chain <- merge_overlap_group(df_merge_chain, merge_level = "TF")
if (nrow(mg_chain) != 1) stop("merge_overlap_group should keep transitive-overlap intervals in one group.")

# 25) merge_overlap_group: reversed wide interval should bridge blocks after normalization.
df_merge_bridge <- data.frame(
  label = c("g1", "g1", "g1"),
  motif_altid = c("M1", "M1", "M1"),
  start = c(10, 12, 100),
  end = c(11, 13, 1),
  strand = c("+", "+", "-"),
  y = c(1, 1, 1),
  stringsAsFactors = FALSE
)
mg_bridge <- merge_overlap_group(df_merge_bridge, merge_level = "TF")
if (nrow(mg_bridge) != 1) stop("merge_overlap_group should merge intervals connected by a reversed wide interval.")
stopifnot(mg_bridge$start[1] == 1, mg_bridge$end[1] == 100)

# 26) add_complete_overlap_groups: ncpu path should match serial output.
df_overlap_parallel <- data.frame(
  label = rep(c("geneA", "geneB", "geneC"), each = 4),
  start = c(10, 11, 10, 12, 20, 21, 20, 22, 30, 31, 30, 32),
  end = c(14, 15, 14, 16, 24, 25, 24, 26, 34, 35, 34, 36),
  motif_altid = rep(c("X1", "X2", "Y1", "Y2"), times = 3),
  stringsAsFactors = FALSE
)
overlap_serial <- add_complete_overlap_groups(df_overlap_parallel, "motif_altid", ncpu = 1)
overlap_parallel <- add_complete_overlap_groups(df_overlap_parallel, "motif_altid", ncpu = 2)
serial_cmp <- overlap_serial[, c("label", "start", "end", "motif_altid", "complete_overlap_group")]
parallel_cmp <- overlap_parallel[, c("label", "start", "end", "motif_altid", "complete_overlap_group")]
serial_cmp$motif_altid <- as.character(serial_cmp$motif_altid)
parallel_cmp$motif_altid <- as.character(parallel_cmp$motif_altid)
serial_cmp <- serial_cmp[order(serial_cmp$label, serial_cmp$start, serial_cmp$end, serial_cmp$motif_altid), ]
parallel_cmp <- parallel_cmp[order(parallel_cmp$label, parallel_cmp$start, parallel_cmp$end, parallel_cmp$motif_altid), ]
rownames(serial_cmp) <- NULL
rownames(parallel_cmp) <- NULL
if (!isTRUE(all.equal(serial_cmp, parallel_cmp, check.attributes = FALSE))) {
  stop("add_complete_overlap_groups parallel path output differs from serial output.")
}

# 27) get_df_polygon: NA motif_altid rows should be ignored safely.
df_poly_na_motif <- data.frame(
  motif_altid = c(NA_character_, NA_character_, "M1", "M1"),
  label = c("g1", "g2", "g1", "g2"),
  y = c(1, 2, 1, 2),
  ymin = c(1, 2, 1, 2),
  ymax = c(1.3, 2.3, 1.3, 2.3),
  start = c(10, 12, 20, 22),
  end = c(14, 16, 24, 26),
  stringsAsFactors = FALSE
)
poly_na_motif <- get_df_polygon(df_poly_na_motif, min_count = 1, max_count = Inf, multiple_connection = "align_from_tss")
if (any(is.na(as.character(poly_na_motif$motif_altid)))) {
  stop("get_df_polygon should skip NA motif_altid rows.")
}

# 28) get_df_polygon: ncpu path should match serial output (ignoring polygon_id labels).
df_poly_parallel <- data.frame(
  motif_altid = c("M1", "M1", "M2", "M2"),
  label = c("g1", "g2", "g1", "g2"),
  y = c(1, 2, 1, 2),
  ymin = c(1, 2, 1, 2),
  ymax = c(1.3, 2.3, 1.3, 2.3),
  start = c(10, 12, 30, 32),
  end = c(14, 16, 34, 36),
  stringsAsFactors = FALSE
)
poly_serial <- get_df_polygon(df_poly_parallel, min_count = 1, max_count = Inf, multiple_connection = "align_from_tss", ncpu = 1)
poly_parallel <- get_df_polygon(df_poly_parallel, min_count = 1, max_count = Inf, multiple_connection = "align_from_tss", ncpu = 2)
serial_cmp <- poly_serial[, c("x", "y", "motif_altid", "alpha_value")]
parallel_cmp <- poly_parallel[, c("x", "y", "motif_altid", "alpha_value")]
serial_cmp$motif_altid <- as.character(serial_cmp$motif_altid)
parallel_cmp$motif_altid <- as.character(parallel_cmp$motif_altid)
serial_cmp <- serial_cmp[order(serial_cmp$motif_altid, serial_cmp$y, serial_cmp$x, serial_cmp$alpha_value), ]
parallel_cmp <- parallel_cmp[order(parallel_cmp$motif_altid, parallel_cmp$y, parallel_cmp$x, parallel_cmp$alpha_value), ]
rownames(serial_cmp) <- NULL
rownames(parallel_cmp) <- NULL
if (!isTRUE(all.equal(serial_cmp, parallel_cmp, check.attributes = FALSE))) {
  stop("get_df_polygon parallel path output differs from serial output.")
}

# 29) compress_long_branches_for_display: extreme outlier branch is shortened in auto mode.
set.seed(1)
tree_lb <- ape::rtree(20)
tree_lb$edge.length <- rep(0.1, length(tree_lb$edge.length))
tree_lb$edge.length[1] <- 10
args_lb <- list(
  long_branch_display = "auto",
  long_branch_ref_quantile = 0.95,
  long_branch_detect_ratio = 5,
  long_branch_cap_ratio = 2.5,
  long_branch_tail_shrink = 0.02,
  long_branch_max_fraction = 0.1
)
lb_auto <- compress_long_branches_for_display(tree_lb, args_lb)
if (!isTRUE(lb_auto$compressed)) stop("compress_long_branches_for_display should compress an extreme outlier branch.")
if (sum(lb_auto$all_edge$is_long_branch_compressed, na.rm = TRUE) != 1) stop("compress_long_branches_for_display should flag exactly one long branch in this fixture.")
if (!(lb_auto$all_edge$display_edge_length[1] < lb_auto$all_edge$original_edge_length[1])) stop("Outlier branch display length was not shortened.")
if (!identical(lb_auto$note, "")) stop("Long-branch compression note should be empty (no plot annotation text).")
lb_no <- compress_long_branches_for_display(
  tree_lb,
  list(
    long_branch_display = "no",
    long_branch_ref_quantile = 0.95,
    long_branch_detect_ratio = 5,
    long_branch_cap_ratio = 2.5,
    long_branch_tail_shrink = 0.02,
    long_branch_max_fraction = 0.1
  )
)
if (isTRUE(lb_no$compressed)) stop("compress_long_branches_for_display should be disabled when long_branch_display=no.")

# 30) prepare_df_rps_for_plot: stitle parsing and numeric coercion should be stable.
df_tip_rps <- data.frame(
  label = factor(c("g1", "g2"), levels = c("g1", "g2")),
  y = c(1, 2),
  stringsAsFactors = FALSE
)
df_rps_raw <- data.frame(
  qacc = c("g1", "g2"),
  sacc = c("PF0001", "PF0002"),
  stitle = c("PF0001,Domain_A", "PF0002,Domain_B"),
  qlen = c("3", "3"),
  slen = c("300", "300"),
  qstart = c("1", "2"),
  qend = c("1", "2"),
  stringsAsFactors = FALSE
)
df_rps_ready <- prepare_df_rps_for_plot(df_rps_raw, df_tip_rps)
if (!all(as.character(df_rps_ready$sacc) == c("Domain_A", "Domain_B"))) {
  stop("prepare_df_rps_for_plot should derive sacc labels from stitle suffix.")
}
if (!all(is.finite(df_rps_ready$qstart) & is.finite(df_rps_ready$qend))) {
  stop("prepare_df_rps_for_plot should coerce qstart/qend to numeric.")
}

# 31) add_alignment_column: alignment blocks should be colored by domain when untrimmed mapping is available.
g_align_in <- list(
  tree = list(
    data = data.frame(
      isTip = c(TRUE, TRUE),
      label = c("g1", "g2"),
      y = c(1, 2),
      tiplab_color = c("black", "black"),
      stringsAsFactors = FALSE
    )
  )
)
args_align <- list(
  font_size = 6,
  margins = c(0, 0, 0, 0)
)
seqs_align <- list(
  g1 = c("01", "01", "01", "01", "01", "01", "01", "01", "01"),
  g2 = c("01", "04", "01", "01", "01", "01", "01", "01", "01")
)
g_align_out <- add_alignment_column(g_align_in, args_align, seqs_align, df_rpsblast = df_rps_raw, seqs_untrim = seqs_align)
if (!("alignment" %in% names(g_align_out))) {
  stop("add_alignment_column should add alignment panel.")
}
aln_rect_data <- g_align_out$alignment$layers[[2]]$data
fills <- as.character(aln_rect_data$fill)
if (!(any(fills == "Domain_A") && any(fills == "Domain_B"))) {
  stop("add_alignment_column should include domain-specific fill labels.")
}
if (!any(fills == "__non_domain__")) {
  stop("add_alignment_column should preserve non-domain regions in a separate fill class.")
}

# 32) add_alignment_column: when trimmed alignment removed leading residues, seqs_untrim should prevent false domain shifts.
g_align_map_in <- list(
  tree = list(
    data = data.frame(
      isTip = c(TRUE),
      label = c("g1"),
      y = c(1),
      tiplab_color = c("black"),
      stringsAsFactors = FALSE
    )
  )
)
seqs_trim_map <- list(
  g1 = c("04", "04", "04", "03", "03", "03", "01", "02", "03")
)
seqs_untrim_map <- list(
  g1 = c("04", "04", "04", "01", "01", "01", "02", "02", "02", "03", "03", "03", "01", "02", "03")
)
df_rps_map <- data.frame(
  qacc = c("g1"),
  sacc = c("PF0001"),
  stitle = c("PF0001,Domain_X"),
  qlen = c("4"),
  slen = c("100"),
  qstart = c("1"),
  qend = c("1"),
  stringsAsFactors = FALSE
)
mapped_idx <- map_trimmed_to_untrimmed_nongap_index(seqs_trim_map$g1, seqs_untrim_map$g1, gap_code = "04")
if (!all(is.na(mapped_idx[1:3])) || !all(mapped_idx[4:9] == 7:12)) {
  stop("map_trimmed_to_untrimmed_nongap_index should map trimmed residues to original untrimmed positions.")
}
g_no_map <- add_alignment_column(g_align_map_in, args_align, seqs_trim_map, df_rpsblast = df_rps_map)
fills_no_map <- as.character(g_no_map$alignment$layers[[2]]$data$fill)
if (any(fills_no_map == "Domain_X")) {
  stop("add_alignment_column should not color domains when seqs_untrim is unavailable.")
}
g_with_map <- add_alignment_column(g_align_map_in, args_align, seqs_trim_map,
                                   df_rpsblast = df_rps_map, seqs_untrim = seqs_untrim_map,
                                   clipkit_mask = c(rep(TRUE, 3), rep(FALSE, 6), rep(TRUE, 6)))
fills_with_map <- as.character(g_with_map$alignment$layers[[2]]$data$fill)
if (any(fills_with_map == "Domain_X")) {
  stop("add_alignment_column should not color a domain if the domain codon was removed during trimming.")
}

# 33) add_alignment_column: overlapping domains should split rectangle height at shared sites.
seqs_overlap <- list(
  g1 = c("01", "02", "03", "01", "02", "03", "01", "02", "03")
)
df_rps_overlap <- data.frame(
  qacc = c("g1", "g1"),
  sacc = c("PF0001", "PF0002"),
  stitle = c("PF0001,Domain_A", "PF0002,Domain_B"),
  qlen = c("3", "3"),
  slen = c("100", "100"),
  qstart = c("1", "2"),
  qend = c("2", "3"),
  stringsAsFactors = FALSE
)
g_overlap <- add_alignment_column(g_align_map_in, args_align, seqs_overlap, df_rpsblast = df_rps_overlap, seqs_untrim = seqs_overlap)
rect_overlap <- g_overlap$alignment$layers[[2]]$data
overlap_block <- rect_overlap[rect_overlap$xmin == 3 & rect_overlap$xmax == 6, , drop = FALSE]
if (nrow(overlap_block) != 2) {
  stop("add_alignment_column should create two stacked rectangles for an overlap block.")
}
if (!all(sort(as.character(overlap_block$fill)) == c("Domain_A", "Domain_B"))) {
  stop("add_alignment_column overlap block should contain both domain colors.")
}
if (!all(abs((overlap_block$ymax - overlap_block$ymin) - 0.45) < 1e-9)) {
  stop("add_alignment_column overlap block should split the row height equally for two domains.")
}

# 34) get_df_domain and add_alignment_column: overlapping domain stack order should be consistent.
df_tip_overlap <- data.frame(
  label = factor(c("g1"), levels = c("g1")),
  y = c(1),
  stringsAsFactors = FALSE
)
df_rps_overlap_ready <- prepare_df_rps_for_plot(df_rps_overlap, df_tip_overlap)
df_domain_overlap <- get_df_domain(df_rps_overlap_ready)
domain_overlap_block <- df_domain_overlap[df_domain_overlap$xmin == 1 & df_domain_overlap$xmax == 2, , drop = FALSE]
if (nrow(domain_overlap_block) != 2) {
  stop("get_df_domain should create two stacked rectangles for an overlap block.")
}
domain_order <- as.character(domain_overlap_block$sacc[order(domain_overlap_block$ymin)])
alignment_order <- as.character(overlap_block$fill[order(overlap_block$ymin)])
if (!identical(domain_order, alignment_order)) {
  stop("Protein domain and alignment overlap stacks should use the same bottom-to-top domain order.")
}

# Gap-separated runs retain endpoints, stacking order and integer split IDs.
# An all-gap tip keeps its backbone, and a tip without domains keeps its fill.
gap_tree <- list(tree=list(data=data.frame(isTip=TRUE, label=c('g1','gap','plain'),
                                         y=1:3, tiplab_color='black')))
gap_sequences <- list(g1=c('01','01','04','01','01','04','01','01','04','01','01','01'),
                      gap=rep('04',12), plain=rep('01',12))
gap_plot <- add_alignment_column(gap_tree,args_align,gap_sequences,
                                df_rpsblast=df_rps_overlap,seqs_untrim=gap_sequences)$alignment
gap_rectangles <- gap_plot$layers[[2]]$data
focal_rectangles <- gap_rectangles[gap_rectangles$label == 'g1',,drop=FALSE]
stopifnot(identical(focal_rectangles$xmin,c(0,3,4,4,6,6,9)),
          identical(focal_rectangles$xmax,c(2,4,5,5,8,8,12)),
          identical(as.character(focal_rectangles$fill),
                    c('Domain_A','Domain_A','Domain_A','Domain_B','Domain_A','Domain_B','Domain_B')),
          identical(focal_rectangles$split_index,c(1L,1L,1L,2L,1L,2L,1L)),
          identical(focal_rectangles$split_total,c(1L,1L,2L,2L,2L,2L,1L)),
          !any(gap_rectangles$label == 'gap'),
          sum(gap_rectangles$label == 'plain') == 1L,
          as.character(gap_rectangles$fill[gap_rectangles$label == 'plain']) == '__non_domain__',
          identical(as.character(gap_plot$layers[[1]]$data$label),c('g1','gap','plain')))

# Domain intervals retain the complete occurrence order and exact schema.
domain_complete <- get_df_domain(df_rps_overlap_ready)
stopifnot(identical(domain_complete$xmin,c(0,1,1,2)),
          identical(domain_complete$xmax,c(1,2,2,2)),
          identical(as.character(domain_complete$sacc),c('Domain_A','Domain_A','Domain_B','Domain_B')),
          identical(domain_complete$label,rep('g1',4)))

cat("genegalleon.treevis package tests passed.\n")

# Stable sweep semantics include simultaneous boundaries, repeated labels,
# clipping, missing domains and first-row validation of missing query IDs.
domain_edge <- data.frame(qacc=c('b','','a','b','a','b',NA,'invalid','outside'),
                         sacc=c('B','A','A','B',NA,'C','A','A','A'),
                         qlen=c(rep(10,7),NA,10),qstart=c(3,1,1,4,5,6,1,1,12),
                         qend=c(5,10,7,9,8,10,10,10,11),ymin=0,ymax=0.75)
domain_edge_result <- get_df_domain(domain_edge)
domain_edge_expected <- data.frame(xmin=c(2,3,5,9,0,0),xmax=c(3,5,9,9,9,7),
                                  ymin=0,ymax=0.75,
                                  sacc=factor(c('B','B','C','C','A','A'),levels=c('A','B','C')),
                                  label=c(rep('b',4),'','a'))
stopifnot(identical(domain_edge_result,domain_edge_expected),
          identical(get_df_domain(transform(domain_edge,qacc=factor(qacc),sacc=factor(sacc))),
                    domain_edge_expected))
domain_empty <- get_df_domain(domain_edge[c(7,1:6,8:9),])
stopifnot(nrow(domain_empty)==0L,
          identical(names(domain_empty),c('xmin','xmax','ymin','ymax','sacc','label')),
          is.character(domain_empty$sacc),is.double(domain_empty$xmin),
          identical(get_df_domain(transform(domain_edge,sacc=NA_character_)),domain_empty))


# Tip labels reserve rendered glyph width and scale with font size.
tip_width <- function(label, font_size=6, figure_width=7.2) {
    tree <- list(data=data.frame(isTip=TRUE, label=label, y=1, tiplab_color="black"))
    args <- list(font_size=font_size, font_size_factor=0.352777778,
                 margins=c(0, 0, 0, 0), width=figure_width)
    attr(add_tiplabel_column(list(tree=tree), args)$tiplabel, "treevis_tiplabel_width_mm")
}
stopifnot(tip_width("WWWW") > tip_width("iiii"),
          tip_width("long_label", figure_width=7.2) == tip_width("long_label", figure_width=16),
          abs((tip_width("long_label", 12)-2) / (tip_width("long_label", 6)-2) - 2) < 1e-6)

intron_tree <- list(data=data.frame(isTip=c(TRUE,TRUE,TRUE), label=c("a","b","c"),
    y=1:3, tiplab_color="black", num_intron=c(0,20,NA)))
intron_plot <- add_integer_column(list(tree=intron_tree),
    list(font_size=6,font_size_factor=0.352777778,margins=c(0,0,0,0)),
    "intron", "num_intron", "I")$intron
stopifnot(identical(intron_plot$data$num_intron, c(0L,20L,NA_integer_)))
