# %%
batch_mode = exists(".gg_tree_plot_args", inherits=FALSE)
cli_args = if (batch_mode) .gg_tree_plot_args else commandArgs(trailingOnly = TRUE)
args = cli_args

# The workflow used to start another R process for this optional dependency.
# Keep its skip behavior, but check in the rendering process before loading R
# packages. Direct invocations retain their existing dependency behavior.
if (Sys.getenv('GG_TREE_PLOT_CHECK_GGIMAGE') == '1') {
  # requireNamespace also returns FALSE for an installed package whose metadata
  # cannot be read. Only an absent installation is the optional-dependency skip;
  # namespace/IO errors must fail the rendering attempt with their real cause.
  ggimage_installed = isNamespaceLoaded('ggimage') ||
    any(file.exists(file.path(.libPaths(), 'ggimage', 'DESCRIPTION')))
  if (!ggimage_installed) {
    cat('ggimage package is unavailable. Disabling run_tree_plot.\n')
    quit(status=42)
  }
  loadNamespace('ggimage')
}

options(lifecycle_verbosity = 'quiet')
suppressWarnings(suppressPackageStartupMessages(library(ape, quietly = TRUE)))
suppressWarnings(suppressPackageStartupMessages(library(cowplot, quietly = TRUE)))
suppressWarnings(suppressPackageStartupMessages(library(ggplot2, quietly = TRUE)))
suppressWarnings(suppressPackageStartupMessages(library(ggtree, quietly = TRUE)))
suppressWarnings(suppressPackageStartupMessages(library(grid, quietly = TRUE)))
suppressWarnings(suppressPackageStartupMessages(library(viridis, quietly = TRUE)))
suppressWarnings(suppressPackageStartupMessages(library(xml2, quietly = TRUE)))
suppressWarnings(suppressPackageStartupMessages(library(rkftools, quietly = TRUE)))
treevis_library = Sys.getenv('GG_TREEVIS_LIBRARY')
suppressWarnings(suppressPackageStartupMessages(library(genegalleon.treevis,
  lib.loc = if (nzchar(treevis_library)) treevis_library else NULL)))
options(stringsAsFactors = FALSE)
plot_input_cache = new.env(parent=emptyenv())
plot_input_signature = function(path) file.info(path)[, c('size', 'mtime', 'ctime'), drop=FALSE]
read_plot_input = function(path, kind) {
  if (is.na(path) || !file.exists(path)) return(NULL)
  resolved = normalizePath(path, mustWork=TRUE)
  # ape uses the .gz suffix. A symlink can point to a file without that suffix.
  gzip_alignment = kind %in% c('alignment', 'protein_alignment') && endsWith(path, '.gz')
  if (!gzip_alignment || endsWith(resolved, '.gz')) path = resolved
  key = paste(kind, path, sep=':')
  before = plot_input_signature(path)
  if (exists(key, envir=plot_input_cache, inherits=FALSE)) {
    cached = get(key, envir=plot_input_cache, inherits=FALSE)
    if (!identical(before, cached$signature)) stop('Plot input changed during rendering: ', path)
    return(cached$value)
  }
  value = if (kind %in% c('domain', 'ancestral_site_posteriors')) {
    read.table(path, sep='\t', header=TRUE, stringsAsFactors=FALSE, comment.char='', quote='', check.name=FALSE)
  } else if (kind == 'clipkit_mask' && endsWith(path, '.columns.tsv')) {
    columns = read.delim(path, header=TRUE, colClasses='integer', na.strings='', fill=FALSE,
                         quote='', comment.char='')
    kept = !is.na(columns$final_position)
    if (!identical(names(columns), c('original_position', 'final_position')) ||
        !identical(columns$original_position, seq_len(nrow(columns))) ||
        !any(kept) || !identical(columns$final_position[kept], seq_len(sum(kept)))) {
      stop('Invalid alignment column map: ', path)
    }
    kept
  } else if (kind == 'clipkit_mask') {
    log = read.table(path, header=FALSE, colClasses=c('integer', 'character', 'NULL', 'NULL'),
                     comment.char='', quote='', fill=FALSE)
    if (!identical(log[[1]], seq_len(nrow(log))) || anyNA(log[[2]]) ||
        any(!log[[2]] %in% c('keep', 'trim'))) {
      stop('Invalid ClipKIT keep/trim log: ', path)
    }
    log[[2]] == 'keep'
  } else {
    ape::read.FASTA(path, type=if (kind == 'protein_alignment') 'AA' else 'DNA')
  }
  if (!identical(before, plot_input_signature(path))) stop('Plot input changed while reading: ', path)
  assign(key, list(path=path, signature=before, value=value), envir=plot_input_cache)
  return(value)
}
place_tree_legend = function(plot) {
  plot + ggplot2::theme(
    legend.position='top', legend.justification='left',
    legend.box='vertical', legend.box.just='left',
    legend.box.spacing=grid::unit(1, 'mm'))
}
measure_tree_legend_height_mm = function(plot) {
  legend = cowplot::get_legend(plot, legend='top')
  if (is.null(legend)) return(0)
  # Include the same explicit gap used by place_tree_legend. Legend margins,
  # keys and text are already part of this grob's physical PDF-device height.
  measured = grid::convertHeight(grid::grobHeight(legend) + grid::unit(1, 'mm'),
                                'mm', valueOnly=TRUE)
  if (length(measured) != 1 || !is.finite(measured) || measured <= 0)
    stop('Invalid external tree legend height.')
  measured
}
script_file_arg = grep('^--file=', commandArgs(), value = TRUE)
if (length(script_file_arg) > 0) {
  script_dir = dirname(normalizePath(sub('^--file=', '', script_file_arg[[1]]), winslash = '/', mustWork = FALSE))
} else {
  script_dir = getwd()
}


cat('arguments:\n')
args = rkftools::get_parsed_args(args, print = TRUE)

# The batch worker protects literal input paths. Only direct CSUBST calls
# can decode escaped commas without changing the files checked by the worker.
panel_specs = unlist(args[grep("^panel[0-9]+$", names(args))])
is_encoded_path_panel = function(spec) grepl('^(domain|alignment)_urlencoded,', spec)
if (batch_mode && any(is_encoded_path_panel(panel_specs))) {
  stop('URL-encoded panel paths require direct Rscript invocation')
}

# Global/relative widths cannot guarantee readable physical column widths.
for (old_option in c('width', 'rel_widths')) {
    if (!is.null(args[[old_option]]) && nzchar(as.character(args[[old_option]])))
        stop('--', old_option, ' is no longer supported; use --panel_widths_mm=tree:60,domain:45 (minimum data-panel mm).')
}

set_default_arg = function(args, key, value) {
  if (!(key %in% names(args)) || is.null(args[[key]]) || !nzchar(as.character(args[[key]]))) {
    args[[key]] = value
  }
  return(args)
}

parse_amino_acid_site_list = function(site_text) {
  if (is.null(site_text) || is.na(site_text) || !nzchar(trimws(as.character(site_text)))) {
    return(integer(0))
  }
  selected_amino_acid_sites = suppressWarnings(as.integer(strsplit(as.character(site_text), ':', fixed = TRUE)[[1]]))
  selected_amino_acid_sites = selected_amino_acid_sites[!is.na(selected_amino_acid_sites)]
  return(selected_amino_acid_sites)
}

read_ancestral_site_posteriors = function(params, index) {
  if (length(params) < index) return(NULL)
  path = params[index]
  value = read_plot_input(path, 'ancestral_site_posteriors')
  if (is.null(value)) stop('Ancestral-site posterior table is unavailable: ', path)
  value
}

add_named_heatmap_column = function(g, args, df_trait, fill_label, gname) {
  return(add_heatmap_column(
    g,
    args,
    df_trait,
    fill_label = fill_label,
    gname = gname
  ))
}

ensure_plot_topology_columns = function(b) {
  if (!('numerical_label' %in% colnames(b))) {
    numerical_label = suppressWarnings(as.integer(as.character(b[['branch_id']])))
    if (any(is.na(numerical_label))) {
      stop('stat_branch is missing numerical_label and branch_id is not integer-coercible.')
    }
    b[['numerical_label']] = numerical_label
  }
  if (!('sister' %in% colnames(b))) {
    b[['sister']] = -999
    if ('parent' %in% colnames(b)) {
      # parent carries the full topology; child1/child2 omit further children.
      children_by_parent = split(seq_len(nrow(b)), as.character(b[['parent']]))
      for (parent_id in intersect(names(children_by_parent), as.character(b[['branch_id']]))) {
        children = children_by_parent[[parent_id]]
        if (length(children) == 2L) {
          b[['sister']][children] = b[['branch_id']][rev(children)]
        }
      }
    }
  }
  return(b)
}

args = set_default_arg(args, 'long_branch_display', 'auto')
args = set_default_arg(args, 'long_branch_ref_quantile', '0.95')
args = set_default_arg(args, 'long_branch_detect_ratio', '5')
args = set_default_arg(args, 'long_branch_cap_ratio', '2.5')
args = set_default_arg(args, 'long_branch_tail_shrink', '0.02')
args = set_default_arg(args, 'long_branch_max_fraction', '0.1')
cat('long_branch_display settings:',
    paste(
      c(
        paste0('mode=', args[['long_branch_display']]),
        paste0('ref_quantile=', args[['long_branch_ref_quantile']]),
        paste0('detect_ratio=', args[['long_branch_detect_ratio']]),
        paste0('cap_ratio=', args[['long_branch_cap_ratio']]),
        paste0('tail_shrink=', args[['long_branch_tail_shrink']]),
        paste0('max_fraction=', args[['long_branch_max_fraction']])
      ),
      collapse = ', '
    ),
    '\n')

# --panel_widths_mm: minimum data-panel widths, e.g. tree:60,domain:45.
# PDF width is computed from content, decorations, and these minima.

# --panelINT: order-sensitive comma-delimited parameters for plotting panels (INT=1, leftmost). e.g., "--panel1 tree,FOO --panel2 heatmap,BAR --panel3 tiplabel"

# tree: phylogenetic tree. format = tree,BRANCH_LENGTH,NODE_LABEL,BRANCH_COLOR,ORIENTATION
# BRANCH_LENGTH: the column name for branch length in the --stat_branch file. e.g., "bl_dated", "bl_rooted", "mapdnds_omega"
# NODE_LABEL: the column name for node labels in the --stat_branch file. e.g., "support_unrooted", "no" to suppress.
# BRANCH_COLOR: the column name for branch colors. e.g., "species", "mapdnds_omega", "ou_native_regime", "no"
# ORIENTATION: tree orientation. "L" for left-to-right time flow, or "R" in reverse.

# heatmap: trait heatmap. format = heatmap,TRANSFORM,GENEWISE_SCALE,REPLICATE_SEPARATOR,INFILE[,LABEL]
# TRANSFORM: value transformation. "no", "log2", "log2p1", "log10", "log10p1"
# GENEWISE_SCALE: trait scaling. "abs" for no-scaling, "rel" for per-row scaling, and "colrel" for per-column scaling to the maximum leaf value
# REPLICATE_SEPARATOR: separator between the experiment name and the replication number in column names. e.g. "_"
# TRAIT_PREFIX: Prefix string specifying the trait columns in the --stat_branch file.
# LABEL: Optional legend title.

# pointplot: trait point plot. format = pointplot,TRANSFORM,GENEWISE_SCALE,REPLICATE_SEPARATOR,INFILE
# TRANSFORM: value transformation. "no", "log2", "log2p1", "log10", "log10p1"
# GENEWISE_SCALE: trait scaling. "abs" for no-scaling, "rel" for per-row scaling, and "colrel" for per-column scaling to the maximum leaf value
# REPLICATE_SEPARATOR: separator between the experiment name and the replication number in column names. e.g. "_"
# TRAIT_PREFIX: Prefix string specifying the trait columns in the --stat_branch file.

# cluster_membership: Gene cluster membership plot. format = cluster_membership,MAXDIST
# MAXDIST: Maximum distance between genes in bp to call the cluster membership.

# localization: One column with adjacent targeting and peroxisome probability squares.
# signal_peptide: Stacked bar plot for cdskit localize signal probabilities.
# peroxisome: Independent cdskit localize peroxisome probability (0-1).

# transmembrane_domain: Number of transmembrane domains predicted by TMHMM.

# intron_number: Number of introns in CDS regions originally obtained from gff file.

# gene_structure: CDS/UTR blocks and introns. format = gene_structure,compressed|linear,width_mm,untrimmed_cds_alignment
# tiplabel: gene names. format = tiplabel
# Width follows rendered text size; --panel_widths_mm supplies minimum panel widths.

# categorical: single-column categorical tile. format = categorical,COLUMN,XLABEL[,MISSING_LABEL]
# COLUMN: the column name in --stat_branch to render for tip rows.
# XLABEL: x-axis label for the panel.
# MISSING_LABEL: optional label shown when values are empty.

# text: tip-aligned text column. format = text,COLUMN,XLABEL[,MAXCHAR]
# COLUMN: the column name in --stat_branch to render for tip rows.
# XLABEL: x-axis label for the panel.
# MAXCHAR: optional maximum number of characters retained before truncation.

# domain: protein domains. format = domain,INFILE,SHOW_INTRONS (yes|no; default no)
# INFILE: rpsblast output tsv. When running rpsblast, please specify -outfmt "6 std qlen slen stitle"

# alignment: nucleotide or amino acid alignment.
# format = alignment,INFILE,UNTRIMMED,cds|protein,CLIPKIT_LOG
# INFILE: alignment fasta file. This can be trimmed or untrimmed alignment.

# fimo: promoter cis-element plot. format = fimo,PROMOTER_BP,QVALUE
# PROMOTER_BP: the size of examined promoters
# QVALUE: q-value cutoff for predicted cis-regulatory motifs

# meme: MEME motif summary. format = meme,INFILE
# INFILE: MEME XML file path.

# amino_acid_site: Amino acid site plot. format = amino_acid_site,GENETIC_CODE,SITES,ALIGNMENT_PATH[,POSTERIORS_TSV]
# GENETIC_CODE: genetic code number. 1 for standard, 4 for mold, 11 for the echinoderm mitochondrial code, etc.
# SITES: colon-delimited amino acid site numbers to plot.
# ALIGNMENT_PATH: path to the alignment file. This can be trimmed or untrimmed alignment.

# site_state: One-character site-state plot. format = site_state,NAME,SITES,ALIGNMENT_PATH[,XLAB[,POSTERIORS_TSV]]
# NAME: internal panel name. Use a unique value when multiple site-state panels are plotted.
# SITES: colon-delimited site numbers to plot.
# ALIGNMENT_PATH: path to a one-character-per-site FASTA alignment.
# XLAB: optional x-axis label.
# POSTERIORS_TSV: Optional amino-acid state probabilities for pies on selected internal branches.

# ortholog: clade orthologs. format = ortholog,ORTHOLOG_PREFIX,INFILE
# ORTHOLOG_PREFIX: gene label prefix to identify species to show orthologs. This string is removed from the clade labels. e.g., "Arabidopsis_thaliana_", "Oryza_sativa_"
# INFILE: "no" or a newick file path. A larger tree can be specified. Number of genes can be different, but the topology can be mergeable to the tree generated from the stat_branch file.

# sequence_similarity: pairwise identity. format = sequence_similarity,ALIGNED_FASTA,MODE,WIDTH_MM,GENETIC_CODE
# MODE describes the input (cds or protein); output is always amino-acid identity.
# CDS is translated by codon, using GENETIC_CODE (default 1). Default width: 15 mm.
# cis_similarity: motif-set Jaccard. format = cis_similarity,FIMO_TSV,PROMOTER_FASTA,QVALUE,WIDTH_MM
# Both inputs are required; default QVALUE=0.01 and WIDTH_MM=15.
# synteny_similarity: pairwise group-set Jaccard heatmap. format = synteny_similarity,INFILE,SEARCH_WINDOW,WIDTH_MM
# Defaults: SEARCH_WINDOW=20 genes per side, WIDTH_MM=15. Missing inputs omit the panel.
# synteny: neighborhood synteny links. format = synteny,INFILE,WINDOW
# INFILE: tsv file generated by synteny_neighbors.py; evalue_cutoff supplies the bottom legend.
# WINDOW: neighborhood size (e.g., 10 for +/-10 genes)

# --protein_convergence: visualization of csubst outputs. format = TOP_PERCENT_TO_SHOW,MAXIMUM_TO_SHOW,FOREGROUND_ONLY,ARITY_RANGE,CB_PATH,CUTOFF_STAT
# TOP_PERCENT_TO_SHOW: how many % of top convergent branch combinations to show.
# MAXIMUM_TO_SHOW: Further limit the number of branch combinations to visualize if TOP_PERCENT_TO_SHOW resulted in greater branch combinations.
# FOREGROUND_ONLY: 'yes' or 'no'. If 'yes', limit the visualization to the foreground taxa.
# ARITY: Minimum-Maximum arity (K) to visualize. e.g. 3-10.
# CB_PATH: PATH to the csubst_cb_?.tsv. If arity is specified as "ARITY", this script automatically finds the cb files for higher-order convergence.
# CUTOFF_STAT: Minimum convergence statistics to visualize. See csubst search --cutoff_stat.

# --show_branch_id: 'yes' or 'no'. Whether to show branch_id (a.k.a., 'branch_id') on depicted branches.

# --event_method: Method to annotate branching events. 'auto', 'generax', or 'species_overlap'. 'generax' is preferred if 'auto'.

# --long_branch_display: Branch display mode. "auto" compresses only extreme outlier branches for readability; "no" disables compression.
# --long_branch_ref_quantile: Reference quantile for branch length baseline in auto mode.
# --long_branch_detect_ratio: Branches longer than ref_quantile * detect_ratio are considered outlier-long.
# --long_branch_cap_ratio: Display cap = ref_quantile * cap_ratio before tail shrink is applied.
# --long_branch_tail_shrink: Shrink ratio applied to (edge_length - display_cap) for outlier-long branches.
# --long_branch_max_fraction: Skip compression when outlier-long branch fraction exceeds this value.

# --pie_chart_value_transformation: 'identity|delog2|delog2p1|delog10|delog10p1'. 


# %%
cat(as.character(Sys.time()), 'Loading infiles.\n')
b = read.table(args[['stat_branch']], header = TRUE, sep = '\t', quote = '', stringsAsFactors = FALSE, fill = TRUE, check.name = FALSE)
if ('hgtfocus_event_count' %in% colnames(b) && any(b[['hgtfocus_event_count']] > 0, na.rm=TRUE) &&
    !exists('add_focused_hgt_node_marks', envir=asNamespace('genegalleon.treevis'), inherits=FALSE)) {
    stop('Focused HGT node marks require the updated genegalleon.treevis package. Rebuild the GeneGalleon runtime.')
}
b = ensure_plot_topology_columns(b)
b = enhance_branch_table(b, args, event_method = args[['event_method']])

# %%
cat(as.character(Sys.time()), 'Starting tree plot.\n')
args[['font_size']] = 6
args[['font_size_factor']] = 0.352777778 # https://stackoverflow.com/questions/17311917/ggplot2-the-unit-of-size
args[['scale_thickness']] = min(b[['branch_thickness']])
args[['scale_label']] = 'Million years ago'
args[['nodelabel_color']] = 'gray50'
args[['nodepoint_size']] = 0.8
args[['trait_point_size']] = 1
args[['margins']] = c(0.03, 0, 0.2, 0) # cm
args[['trait_axis_label']] = 'Expression'
args[['node_colors']] = c('D' = 'red', 'R' = 'orange', 'S' = 'blue', 'H' = 'darkturquoise')
cat('node_colors:', names(args[['node_colors']]), '=', args[['node_colors']], '\n')

tree_flag = 0
g = list()
df_rpsblast = NULL
# CSUBST escapes paths containing commas. Split fields before decoding.
path_panel_params = function(spec) {
  params = strsplit(spec, ',', fixed=TRUE)[[1]]
  if (is_encoded_path_panel(spec)) {
    params[-1] = vapply(params[-1], utils::URLdecode, character(1), USE.NAMES=FALSE)
  }
  params
}
domain_specs = panel_specs[grepl('^domain', panel_specs)]
if (length(domain_specs) > 0) {
  path_rpsblast = path_panel_params(domain_specs[[1]])[2]
  if (file.exists(path_rpsblast)) {
    df_rpsblast = read_plot_input(path_rpsblast, 'domain')
  }
}
for (col in panel_specs) {
  if (grepl('^tree', col)) {
    dist_col = strsplit(col, ',')[[1]][2]
    nodelabel_col = strsplit(col, ',')[[1]][3]
    branch_color = strsplit(col, ',')[[1]][4]
    orientation = strsplit(col, ',')[[1]][5]
    if (endsWith(branch_color, '_regime')) {
      col_pattern = paste0(sub('_regime$', '', branch_color), '_mu_')
      num_trait = sum(startsWith(colnames(b)[colnames(b) != paste0(col_pattern, 'complementarity')], col_pattern))
      args[['trait_colors']] = get_trait_colors(num_trait, method = 'continuous')
    }
    g = add_tree_column(g, args, b, dist_col, nodelabel_col, branch_color, orientation, 
                        args[['pie_chart_value_transformation']], args[['species_color_table']])
    if (tree_flag == 0) {
      tree = table2phylo(df = b, name_col = 'node_name', dist_col = dist_col)
      if (dist_col == 'bl_dated') {
        try_out = try(rkftools::force_ultrametric(tree, stop_if_larger_change = 0.1), silent = TRUE)
        if (class(try_out) != "try-error") {
          tree = try_out
        }
      }
      names(g)[grepl('^tree,', names(g))] = 'tree'
      tree_flag = 1
    }
    if ('protein_convergence' %in% names(args)) {
      param_split = strsplit(args[['protein_convergence']], ',')[[1]]
      top_percent_to_show = as.numeric(param_split[1])
      max_num_to_show = as.numeric(param_split[2])
      is_target_only = ifelse(param_split[3] == 'yes', TRUE, FALSE)
      arity_range = param_split[4]
      cb_path = param_split[5]
      cutoff_stat = paste(param_split[6:length(param_split)], collapse = ',')
      g[['tree']] = overlay_convergence(g[['tree']], top_percent_to_show, max_num_to_show, is_target_only, 
                                        arity_range, cb_path, cutoff_stat, node_label='highest_arity')
    }
    if ('branch_combination' %in% names(args)) {
      branch_combination = as.numeric(strsplit(args[['branch_combination']], ',')[[1]])
      g[['tree']] = overlay_branch_combination(g[['tree']], branch_combination)
    }
  } else if (grepl('^heatmap', col)) {
    transform = strsplit(col, ',')[[1]][2]
    scale = strsplit(col, ',')[[1]][3]
    replicate_sep = strsplit(col, ',')[[1]][4]
    trait_prefix = strsplit(col, ',')[[1]][5]
    trait_label = ifelse(length(strsplit(col, ',')[[1]]) >= 6, strsplit(col, ',')[[1]][6], 'Expression')
    df_trait = get_df_trait(b, transform, scale, trait_prefix)
    if (ncol(df_trait) > 0L) {
      df_trait = merge_replicates(trait_table = df_trait, replicate_sep = replicate_sep)
    }
    args[['trait_colors']] = get_trait_colors(ncol(df_trait), method = 'continuous')
    g = add_named_heatmap_column(
      g,
      args,
      df_trait,
      fill_label = trait_label,
      gname = paste0('heatmap,', trait_prefix)
    )
  } else if (grepl('^pointplot', col)) {
    transform = strsplit(col, ',')[[1]][2]
    scale = strsplit(col, ',')[[1]][3]
    replicate_sep = strsplit(col, ',')[[1]][4]
    trait_prefix = strsplit(col, ',')[[1]][5]
    df_trait = get_df_trait(b, transform, scale, trait_prefix)
    num_color = 0L
    if (ncol(df_trait) > 0L) {
      num_color = ncol(merge_replicates(trait_table = df_trait, replicate_sep = replicate_sep))
    }
    args[['trait_colors']] = get_trait_colors(num_color, method = 'continuous')
    g = add_pointplot_column(g, args, df_trait, replicate_sep)
  } else if (grepl('^tiplabel', col)) {
    g = add_tiplabel_column(g, args)
  } else if (grepl('^categorical', col)) {
    categorical_params = strsplit(col, ',')[[1]]
    categorical_col = categorical_params[2]
    categorical_xlab = categorical_params[3]
    categorical_missing_label = ifelse(length(categorical_params) >= 4, categorical_params[4], '-')
    g = add_categorical_column(g, args, gname = paste('categorical', categorical_col, categorical_xlab, sep=','), col = categorical_col, xlab = categorical_xlab, missing_label = categorical_missing_label)
  } else if (grepl('^text', col)) {
    text_params = strsplit(col, ',')[[1]]
    text_col = text_params[2]
    text_xlab = text_params[3]
    text_max_nchar = ifelse(length(text_params) >= 4, as.integer(text_params[4]), 18)
    g = add_text_column(g, args, gname = paste('text', text_col, text_xlab, sep=','), col = text_col, xlab = text_xlab, max_nchar = text_max_nchar)
  } else if (grepl('^localization$', col)) {
    g = add_localization_column(g, args)
  } else if (grepl('^signal_peptide', col)) {
    g = add_signal_peptide_column(g, args)
  } else if (grepl('^peroxisome$', col)) {
    g = add_peroxisome_column(g, args)
  } else if (grepl('^transmembrane_domain', col)) {
    g = add_integer_column(g = g, args = args, gname = 'tm', col = 'tmhmm_predhel', xlab = 'TM')
  } else if (grepl('^gene_structure($|,)', col)) {
    params = strsplit(col, ',')[[1]]
    g = add_gene_structure_column(g, args,
        mode=if (length(params) >= 2) params[2] else 'compressed',
        width_mm=if (length(params) >= 3) as.numeric(params[3]) else 23,
        path_alignment=if (length(params) >= 4) params[4] else NULL)
  } else if (grepl('^intron_number', col)) {
    g = add_integer_column(g = g, args = args, gname = 'intron', col = 'num_intron', xlab = 'Intron number')
  } else if (grepl('^cluster_membership', col)) {
    max_bp_membership = as.numeric(strsplit(col, ',')[[1]][2])
    g = add_cluster_membership_column(g = g, args = args, gname = 'cluster_membership', max_bp_membership = max_bp_membership)
  } else if (grepl('^domain', col)) {
    domain_params = path_panel_params(col)
    path_rpsblast = domain_params[2]
    show_domain_introns = length(domain_params) >= 3 && domain_params[3] == 'yes'
    if (file.exists(path_rpsblast)) {
      df_rpsblast = read_plot_input(path_rpsblast, 'domain')
    } else {
      df_rpsblast = NULL
    }
    g = add_protein_domain_column(g, args, df_rpsblast, show_introns=show_domain_introns)
  } else if (grepl('^alignment', col)) {
    alignment_params = path_panel_params(col)
    path_seqs = alignment_params[2]
    path_seqs_untrim = ifelse(length(alignment_params) >= 3, alignment_params[3], NA)
    sequence_mode = if (length(alignment_params) >= 4L) alignment_params[4] else 'cds'
    sequence_mode = match.arg(sequence_mode, c('cds', 'protein'))
    alignment_kind = if (sequence_mode == 'protein') 'protein_alignment' else 'alignment'
    clipkit_log = if (length(alignment_params) >= 5L) alignment_params[5] else ''
    clipkit_mask = NULL
    if (nzchar(clipkit_log)) {
      if (!file.exists(clipkit_log)) stop('ClipKIT log not found: ', clipkit_log)
      clipkit_mask = read_plot_input(clipkit_log, 'clipkit_mask')
    }
    if (file.exists(path_seqs)) {
      seqs = read_plot_input(path_seqs, alignment_kind)
    } else {
      seqs = NULL
    }
    if (!is.na(path_seqs_untrim) && file.exists(path_seqs_untrim)) {
      seqs_untrim = read_plot_input(path_seqs_untrim, alignment_kind)
    } else {
      seqs_untrim = NULL
    }
    g = add_alignment_column(g, args, seqs, df_rpsblast = df_rpsblast, seqs_untrim = seqs_untrim,
                             sequence_mode=sequence_mode, clipkit_mask=clipkit_mask)
  } else if (grepl('^fimo', col)) {
    xmax = as.integer(strsplit(col, ',')[[1]][2])
    qvalue = as.numeric(strsplit(col, ',')[[1]][3])
    g = add_fimo_column(g, args, qname = 'fimo', xmax = xmax, qvalue, multiple_connection = 'align_from_tss')
  } else if (grepl('^meme', col)) {
    path_meme = strsplit(col, ',')[[1]][2]
    g = add_meme_column(g, args, path_meme = path_meme)
  } else if (grepl('^amino_acid_site', col)) {
      amino_acid_site_params = strsplit(col, ',', fixed = TRUE)[[1]]
      genetic_code = as.integer(amino_acid_site_params[2])
      selected_amino_acid_sites = parse_amino_acid_site_list(amino_acid_site_params[3])
      cds_aln_file = ifelse(length(amino_acid_site_params) >= 4, amino_acid_site_params[4], '')
      posteriors = read_ancestral_site_posteriors(amino_acid_site_params, 5L)
      if (!is.null(posteriors) && (length(selected_amino_acid_sites) == 0 || !file.exists(cds_aln_file))) {
          stop('Ancestral-site pies require an amino acid site alignment and selected sites.')
      }
      if (length(selected_amino_acid_sites) == 0) {
          cat('Amino acid site list is empty. amino_acid_site column will not be added.\n')
      } else if (file.exists(cds_aln_file)) {
          cds_aln = ape::read.FASTA(cds_aln_file, type = 'DNA')
          aa_aln = ape::trans(x = cds_aln, code = genetic_code, codonstart = 1)
          tidy_aln = treevis_tidy_msa(aa_aln)
          g = add_amino_acid_site_column(g, args, tidy_aln, selected_amino_acid_sites, posteriors = posteriors)
      } else {
          cat('CDS alignment file not found. Skipping.\n')
      }
  } else if (grepl('^site_state', col)) {
      site_state_params = strsplit(col, ',', fixed = TRUE)[[1]]
      qname = ifelse(length(site_state_params) >= 2, site_state_params[2], 'site_state')
      selected_state_sites = parse_amino_acid_site_list(site_state_params[3])
      state_aln_file = ifelse(length(site_state_params) >= 4, site_state_params[4], '')
      xlab = ifelse(length(site_state_params) >= 5, site_state_params[5], 'Site state')
      posteriors = read_ancestral_site_posteriors(site_state_params, 6L)
      if (!is.null(posteriors) && (length(selected_state_sites) == 0 || !file.exists(state_aln_file))) {
          stop('Ancestral-site pies require an amino acid site alignment and selected sites.')
      }
      if (length(selected_state_sites) == 0) {
          cat('Site-state list is empty. site_state column will not be added.\n')
      } else if (file.exists(state_aln_file)) {
          tidy_aln = read_site_state_alignment(state_aln_file, selected_state_sites)
          g = add_site_state_column(g, args, tidy_aln, selected_state_sites, qname = qname,
                                    xlab = xlab, posteriors = posteriors)
      } else {
          cat('Site-state alignment file not found. Skipping.\n')
      }
  } else if (grepl('^ortholog', col)) {
    ortholog_prefix = strsplit(col, ',')[[1]][2]
    path_ortho_nwk = strsplit(col, ',')[[1]][3]
    g = add_ortholog_column(g, args, tree, ortholog_prefix, path_ortho_nwk)
  } else if (grepl('^sequence_similarity,', col)) {
    params = strsplit(col, ',')[[1]]
    g = add_sequence_similarity_column(g, args, params[2],
        sequence_mode=if (length(params) >= 3) params[3] else 'cds',
        width_mm=if (length(params) >= 4) as.numeric(params[4]) else 15,
        genetic_code=if (length(params) >= 5) as.integer(params[5]) else 1)
  } else if (grepl('^cis_similarity,', col)) {
    params = strsplit(col, ',')[[1]]
    g = add_cis_similarity_column(g, args, params[2], params[3],
        qvalue=if (length(params) >= 4) as.numeric(params[4]) else 0.01,
        width_mm=if (length(params) >= 5) as.numeric(params[5]) else 15)
  } else if (grepl('^synteny_similarity,', col)) {
    params = strsplit(col, ',')[[1]]
    g = add_synteny_similarity_column(g, args, params[2],
        search_window=if (length(params) >= 3) as.numeric(params[3]) else 20,
        width_mm=if (length(params) >= 4) as.numeric(params[4]) else 15)
  } else if (grepl('^synteny', col)) {
    synteny_params = strsplit(col, ',')[[1]]
    path_synteny = ifelse(length(synteny_params) >= 2, synteny_params[2], '')
    synteny_window = ifelse(length(synteny_params) >= 3, as.integer(synteny_params[3]), 10)
    g = add_synteny_column(g, args, gname='synteny', path_synteny=path_synteny, synteny_window=synteny_window)
  } else {
    cat('Unknown --plot specification. Skipping:', col, '\n')
  }
}

# Hide the redundant domain marks regardless of panel ordering.
if ('gene_structure' %in% names(g) && 'domain' %in% names(g)) {
    keep = !vapply(g[['domain']]$layers, function(layer) {
        isTRUE(attr(layer, 'treevis_intron_marks'))
    }, logical(1))
    g[['domain']]$layers = g[['domain']]$layers[keep]
}
height = max(3, length(tree[['tip.label']]) / 10)
if ('synteny' %in% names(g)) height = height + 1.4
tree_panel_names = grep('^tree($|,)', names(g), value=TRUE)
for (name in tree_panel_names) g[[name]] = place_tree_legend(g[[name]])
# Measure using the same device/font metrics as the final PDF.
measurement_pdf = tempfile(fileext='.pdf')
grDevices::pdf(measurement_pdf)
requested_height_mm = height * 25.4
layout_mm = tryCatch({
    tree_legend_height_mm = max(c(0, vapply(g[tree_panel_names], measure_tree_legend_height_mm, numeric(1))))
    requested_height_mm = requested_height_mm + tree_legend_height_mm
    cat('External tree legend height (mm):', tree_legend_height_mm, '\n')
    treevis_layout_mm(g, args[['panel_widths_mm']], height_mm=requested_height_mm)
  },
    finally = { grDevices::dev.off(); unlink(measurement_pdf) })
# An older installed treevis package returns widths without height_mm. The
# requested height remains valid when no square expression panel enlarged it.
output_height_mm = layout_mm$height_mm
if (is.null(output_height_mm)) output_height_mm = requested_height_mm
if (length(output_height_mm) != 1 || !is.finite(output_height_mm) || output_height_mm <= 0)
    stop('Invalid tree plot height from treevis_layout_mm.')
rel_widths = layout_mm$widths_mm
base_width = layout_mm$width_mm / 25.4
cat('Column widths (mm):', paste(names(rel_widths), round(rel_widths, 2), collapse='; '), '\n')
cat('PDF width (mm):', layout_mm$width_mm, '\n')
cp = cowplot::plot_grid(plotlist = layout_mm$plots, nrow = 1, align = 'h', axis = 'bt', rel_widths = rel_widths)
# plot_grid adds one layer per column. Draw domains last so the backgrounds
# of columns on the right cannot cover its overflowing bottom legend.
if ('domain' %in% names(g)) {
    domain_layer = match('domain', names(g))
    cp$layers = cp$layers[c(setdiff(seq_along(cp$layers), domain_layer), domain_layer)]
}
cat('Writing the plot pdf and svg.\n')
for (key in ls(plot_input_cache, all.names=TRUE)) {
  cached = get(key, envir=plot_input_cache, inherits=FALSE)
  if (!identical(cached$signature, plot_input_signature(cached$path)))
    stop('Plot input changed before publication: ', cached$path)
}
extensions = c('.pdf')
for (extension in extensions) {
  cowplot::save_plot(
    filename = paste0('stat_branch2tree_plot', extension),
    plot = cp,
    nrow = 1,
    base_height = output_height_mm / 25.4,
    base_width = base_width,
    units = 'in',
    dpi = 300,
    limitsize = FALSE,
    bg = 'transparent'
  )
}
cat(as.character(Sys.time()), 'stat_branch2tree_plot completed successfully. Exiting.\n')

# %%
