# cafe_go_enrichment.r
# Usage:
# Rscript ${dir_myscript}/cafe_go_enrichment.r \
# "${dir_cafe_output}/Gamma_change.tab" \
# "${dir_cafe_output}/Gamma_branch_probabilities.tab" \
# "${file_gene_id}" \
# "${file_go_annotation}" \
# "${dir_go_enrichment}" \
# "${target_branch_go}" \
# "${change_direction_go}" \
# "${go_category}"

cat(as.character(Sys.time()), "Starting cafe_go_enrichment.r\n")

read_tsv_base <- function(path, na = character()) {
  widths <- count.fields(path, sep = "\t", quote = "", comment.char = "", blank.lines.skip = TRUE)
  if (!length(widths) || anyNA(widths) || any(widths != widths[1])) {
    stop("Malformed TSV row width: ", path)
  }
  header <- names(read.delim(path, nrows = 0, sep = "\t", quote = "", comment.char = "",
    check.names = FALSE, row.names = NULL, fill = FALSE))
  classes <- rep(NA_character_, length(header))
  classes[header %in% c("FamilyID", "#FamilyID", "Orthogroup", "gene_id")] <- "character"
  # Orthogroup membership tables contain identifiers in species columns too.
  if ("Orthogroup" %in% header) classes[] <- "character"
  read.delim(
    path,
    header = TRUE,
    sep = "\t",
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE,
    check.names = FALSE,
    row.names = NULL,
    fill = FALSE,
    colClasses = classes,
    na.strings = na
  )
}


validate_event_cafe_tables <- function(changes, probabilities) {
  normalize_ids <- function(x, label) {
    if (length(names(x)) && names(x)[1] == "#FamilyID") names(x)[1] <- "FamilyID"
    if (!"FamilyID" %in% names(x) || anyDuplicated(names(x)) || anyNA(x$FamilyID) ||
        anyDuplicated(x$FamilyID) || any(!nzchar(x$FamilyID))) {
      stop("Invalid FamilyID/header in ", label)
    }
    x
  }
  changes <- normalize_ids(changes, "changes")
  probabilities <- normalize_ids(probabilities, "branch probabilities")
  branches <- setdiff(names(changes), "FamilyID")
  if (!length(branches) || !setequal(names(changes), names(probabilities)) ||
      !all(probabilities$FamilyID %in% changes$FamilyID)) {
    stop("CAFE change/probability branch columns or family identities disagree.")
  }
  if (!all(vapply(changes[branches], is.numeric, logical(1))) ||
      any(!is.finite(as.matrix(changes[branches]))) ||
      any(as.matrix(changes[branches]) != trunc(as.matrix(changes[branches])))) {
    stop("CAFE changes must be finite integer values.")
  }
  # Absent rows are CAFE's unreported families, not zero-probability flags.
  # Missing cells in a reported row must not silently remove that family's
  # otherwise valid events through rowSums(NA). Preserve the legacy root-column
  # convention only when the whole probability column is missing and every
  # reconstructed change in that column is zero. Native family mode additionally
  # validates the exact root identity against its ASR tree below.
  if (nrow(probabilities)) {
    for (branch in branches) {
      values <- probabilities[[branch]]
      missing <- is.na(values)
      root_column <- all(missing) && all(changes[[branch]] == 0)
      if (root_column) next
      if (!is.numeric(values) || any(missing) || any(!is.finite(values)) ||
          any(values < 0 | values > 1)) {
        stop("Incomplete or invalid branch probabilities in reported family rows: ", branch)
      }
    }
  }
  list(changes = changes, probabilities = probabilities)
}


write_tsv_base <- function(df, path) {
  write.table(df, file = path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE, na = "NA")
}

resolve_target_branch_id <- function(target_branch, branch_columns) {
  exact_matches <- branch_columns[branch_columns == target_branch]
  if (length(exact_matches) == 1) {
    return(exact_matches)
  }
  if (length(exact_matches) > 1) {
    stop("Multiple exact branches found for target branch: ", paste(exact_matches, collapse = ", "))
  }
  fixed_matches <- grep(target_branch, branch_columns, value = TRUE, fixed = TRUE)
  suffix <- ""
  if (length(fixed_matches) > 0) {
    suffix <- paste0(". Fixed substring candidate(s): ", paste(fixed_matches, collapse = ", "))
  }
  stop("Target branch not found in the CAFE tree: ", target_branch, suffix)
}

resolve_go_reference_species <- function(path, species_columns, explicit = "") {
  species <- if (nzchar(explicit)) explicit else sub("[._]annotation\\.tsv$", "", basename(path))
  if (sum(species_columns == species) != 1L) {
    stop("GO reference species must match exactly one orthogroup column: ", species,
         ". Use a native *_annotation.tsv / legacy *.annotation.tsv filename or supply annotation_species.")
  }
  species
}

split_tokens <- function(x, sep) {
  if (is.na(x) || x == "") {
    return(NA_character_)
  }
  strsplit(as.character(x), sep, fixed = TRUE)[[1]]
}

explode_rows <- function(df, col, sep) {
  if (nrow(df) == 0) {
    return(df)
  }
  pieces <- lapply(df[[col]], split_tokens, sep = sep)
  idx <- rep(seq_len(nrow(df)), lengths(pieces))
  out <- df[idx, , drop = FALSE]
  out[[col]] <- unlist(pieces, use.names = FALSE)
  rownames(out) <- NULL
  out
}

explode_rows_multi <- function(df, cols, sep) {
  if (nrow(df) == 0) {
    return(df)
  }
  out_list <- vector("list", nrow(df))
  for (i in seq_len(nrow(df))) {
    pieces <- lapply(cols, function(col) split_tokens(df[[col]][i], sep = sep))
    max_len <- max(lengths(pieces))
    row_df <- df[rep(i, max_len), , drop = FALSE]
    for (j in seq_along(cols)) {
      vals <- pieces[[j]]
      if (length(vals) < max_len) {
        vals <- c(vals, rep(NA_character_, max_len - length(vals)))
      }
      row_df[[cols[j]]] <- vals
    }
    out_list[[i]] <- row_df
  }
  out <- do.call(rbind, out_list)
  rownames(out) <- NULL
  out
}

normalise_go_annotations <- function(df) {
  # Native UniProt uses C/F/P and semicolons without spaces. Legacy tables use
  # CC/MF/BP and "; ". Both require one aspect and term for each GO ID.
  fields <- c("go_ids", "go_aspects", "go_terms")
  split_go <- function(value, field) {
    if (is.na(value) || !nzchar(value)) return(character())
    if (field == "go_terms") trimws(strsplit(value, "; ", fixed=TRUE)[[1]])
    else trimws(strsplit(value, ";", fixed=TRUE)[[1]])
  }
  pieces <- lapply(fields, function(field) lapply(df[[field]], split_go, field=field))
  counts <- lapply(pieces, lengths)
  bad <- counts[[1]] != counts[[2]] | counts[[1]] != counts[[3]]
  if (any(bad)) stop("GO IDs, aspects and terms are not aligned for gene ", df$gene_id[which(bad)[1]],
    ". Rebuild UniProt metadata from its source DAT; independently deduplicated aspects cannot be recovered.")
  out <- df[rep(seq_len(nrow(df)), counts[[1]]), , drop=FALSE]
  for (i in seq_along(fields)) out[[fields[i]]] <- unlist(pieces[[i]], use.names=FALSE)
  aliases <- c(C="CC", F="MF", P="BP", CC="CC", MF="MF", BP="BP")
  mapped <- unname(aliases[out$go_aspects])
  if (anyNA(mapped)) stop("Invalid GO annotation aspect; expected C/F/P or CC/MF/BP.")
  out$go_aspects <- mapped
  if (any(!grepl("^GO:", out$go_ids)) || any(!nzchar(out$go_terms))) stop("Invalid GO ID or empty GO term.")
  rownames(out) <- NULL
  out
}

pivot_longer_base <- function(df, id_col) {
  if (nrow(df) == 0) {
    return(data.frame(FamilyID = character(), branch = character(), is_change = numeric(), stringsAsFactors = FALSE))
  }
  value_cols <- setdiff(colnames(df), id_col)
  long_df <- reshape(
    df,
    direction = "long",
    varying = value_cols,
    v.names = "is_change",
    timevar = "branch",
    times = value_cols
  )
  long_df <- long_df[, c(id_col, "branch", "is_change"), drop = FALSE]
  rownames(long_df) <- NULL
  long_df
}

summarise_orthogroup_targets <- function(df) {
  if (nrow(df) == 0) {
    return(data.frame(
      FamilyID = character(),
      gene_ids = character(),
      sprot_bests = character(),
      sprot_recnames = character(),
      stringsAsFactors = FALSE
    ))
  }
  family_ids <- unique(df$FamilyID)
  rows <- split(seq_len(nrow(df)), match(df$FamilyID, family_ids))
  collapse <- function(values) {
    unname(vapply(rows, function(idx) paste0(values[idx], collapse = "; "), character(1)))
  }
  out <- data.frame(
    FamilyID = family_ids,
    gene_ids = NA_character_,
    sprot_bests = NA_character_,
    sprot_recnames = NA_character_,
    stringsAsFactors = FALSE
  )
  out$gene_ids <- collapse(df$gene_id)
  out$sprot_bests <- collapse(df$sprot_best)
  out$sprot_recnames <- collapse(df$sprot_recname)
  out
}

summarise_go_enrichment <- function(event_go_df, total_target_events, total_other_events, p_value_threshold) {
  out_cols <- c(
    "go_ids", "go_aspects", "go_terms",
    "n_change_in_target_in_go", "n_change_out_target_in_go",
    "n_change_in_target_out_go", "n_change_out_target_out_go",
    "odds_ratio", "p_value", "p_value_adjusted", "orthogroup_in_target"
  )

  if (nrow(event_go_df) == 0) {
    empty <- as.data.frame(setNames(replicate(length(out_cols), character(), simplify = FALSE), out_cols), stringsAsFactors = FALSE)
    empty$n_change_in_target_in_go <- numeric()
    empty$n_change_out_target_in_go <- numeric()
    empty$n_change_in_target_out_go <- numeric()
    empty$n_change_out_target_out_go <- numeric()
    empty$odds_ratio <- numeric()
    empty$p_value <- numeric()
    empty$p_value_adjusted <- numeric()
    return(list(all = empty, significant = empty))
  }

  key <- paste(event_go_df$go_ids, event_go_df$go_aspects, event_go_df$go_terms, sep = "\r")
  uniq_key <- unique(key)
  rows <- vector("list", length(uniq_key))
  row_idx <- 0L

  for (k in uniq_key) {
    tmp <- event_go_df[key == k, , drop = FALSE]
    n_target <- sum(tmp$is_target, na.rm = TRUE)
    n_other <- sum(!tmp$is_target, na.rm = TRUE)
    if (n_target <= 0) {
      next
    }
    key_parts <- strsplit(k, "\r", fixed = TRUE)[[1]]
    fisher_mat <- matrix(
      c(
        n_target,
        n_other,
        total_target_events - n_target,
        total_other_events - n_other
      ),
      nrow = 2
    )
    fisher_res <- fisher.test(fisher_mat, alternative = "greater")

    row_idx <- row_idx + 1L
    rows[[row_idx]] <- data.frame(
      go_ids = key_parts[1],
      go_aspects = key_parts[2],
      go_terms = key_parts[3],
      n_change_in_target_in_go = n_target,
      n_change_out_target_in_go = n_other,
      n_change_in_target_out_go = total_target_events - n_target,
      n_change_out_target_out_go = total_other_events - n_other,
      odds_ratio = if (!is.null(fisher_res$estimate)) unname(fisher_res$estimate) else NA_real_,
      p_value = fisher_res$p.value,
      orthogroup_in_target = paste0(unique(tmp$FamilyID[tmp$is_target]), collapse = ", "),
      stringsAsFactors = FALSE
    )
  }

  if (row_idx == 0L) {
    empty <- as.data.frame(setNames(replicate(length(out_cols), character(), simplify = FALSE), out_cols), stringsAsFactors = FALSE)
    empty$n_change_in_target_in_go <- numeric()
    empty$n_change_out_target_in_go <- numeric()
    empty$n_change_in_target_out_go <- numeric()
    empty$n_change_out_target_out_go <- numeric()
    empty$odds_ratio <- numeric()
    empty$p_value <- numeric()
    empty$p_value_adjusted <- numeric()
    return(list(all = empty, significant = empty))
  }

  go_enrich_df <- do.call(rbind, rows[seq_len(row_idx)])
  go_enrich_df$p_value_adjusted <- p.adjust(go_enrich_df$p_value, method = "BH")
  go_enrich_df <- go_enrich_df[order(go_enrich_df$p_value_adjusted, go_enrich_df$p_value), , drop = FALSE]
  go_enrich_df <- go_enrich_df[, out_cols, drop = FALSE]

  go_enrich_sig_df <- go_enrich_df[go_enrich_df$p_value_adjusted < p_value_threshold, , drop = FALSE]
  go_enrich_sig_df <- go_enrich_sig_df[order(go_enrich_sig_df$p_value_adjusted), , drop = FALSE]
  list(all = go_enrich_df, significant = go_enrich_sig_df)
}


event_go_universe <- function(orthogroup_go_df, family_ids) {
  # Eligibility uses CAFE family identities and fixed reference annotation only.
  # Neither observed changes, branch flags nor the requested direction enter here.
  background <- unique(orthogroup_go_df[orthogroup_go_df$FamilyID %in% family_ids,
    c("FamilyID", "go_ids", "go_aspects", "go_terms"), drop = FALSE])
  metadata <- unique(background[, c("go_ids", "go_aspects", "go_terms"), drop = FALSE])
  if (!nrow(metadata) || anyNA(metadata) || anyDuplicated(metadata$go_ids)) {
    stop("A nonempty fixed GO universe requires consistent GO ID, aspect and term metadata.")
  }
  counts <- table(background$go_ids)
  metadata$n_background_families <- as.integer(counts[metadata$go_ids])
  metadata <- metadata[order(metadata$go_ids), , drop = FALSE]
  rownames(metadata) <- NULL
  metadata
}


annotation_go_map <- function(orthogroups, annotation, reference_species, go_category) {
  if (!all(c("Orthogroup", reference_species) %in% names(orthogroups)) ||
      anyNA(orthogroups$Orthogroup) || anyDuplicated(orthogroups$Orthogroup)) {
    stop("Fixed GO background requires unique, nonmissing orthogroup identities.")
  }
  required <- c("gene_id", "go_ids", "go_aspects", "go_terms")
  if (!all(required %in% names(annotation))) stop("GO annotation columns are missing.")
  mapping <- orthogroups[, c("Orthogroup", reference_species), drop = FALSE]
  mapping <- explode_rows(mapping, reference_species, sep = ", ")
  names(mapping) <- c("FamilyID", "gene_id")
  annotation <- normalise_go_annotations(annotation[, required, drop = FALSE])
  annotation <- annotation[annotation$go_aspects %in% go_category, , drop = FALSE]
  out <- merge(mapping, annotation, by = "gene_id", all.x = TRUE, sort = FALSE)
  unique(out[!is.na(out$go_ids), c("FamilyID", "go_ids", "go_aspects", "go_terms"), drop = FALSE])
}


freeze_event_go_universe <- function(change_file, gene_id_file, annotation_file, output_file,
                                     go_category, reference_species = "") {
  if (file.exists(output_file)) stop("Fixed GO universe already exists; use a new path.")
  if (!length(go_category) || anyDuplicated(go_category) || !all(go_category %in% c("BP", "MF", "CC"))) {
    stop("Invalid fixed GO background aspects.")
  }
  change <- read_tsv_base(change_file)
  if (length(names(change)) && names(change)[1] == "#FamilyID") names(change)[1] <- "FamilyID"
  if (!"FamilyID" %in% names(change) || anyNA(change$FamilyID) || anyDuplicated(change$FamilyID)) {
    stop("Fixed GO background requires unique CAFE FamilyID rows.")
  }
  groups <- read_tsv_base(gene_id_file)
  ref <- resolve_go_reference_species(annotation_file, setdiff(names(groups), "Orthogroup"), reference_species)
  mapping <- annotation_go_map(groups, read_tsv_base(annotation_file), ref, go_category)
  universe <- event_go_universe(mapping, change$FamilyID)
  write_tsv_base(universe, output_file)
  invisible(universe)
}


tarone_testability <- function(minimum_p, alpha = 0.05) {
  if (!is.numeric(minimum_p) || !length(minimum_p) || any(!is.finite(minimum_p)) ||
      any(minimum_p < 0 | minimum_p > 1) || length(alpha) != 1 || !is.finite(alpha) || alpha <= 0 || alpha >= 1) {
    stop("Tarone requires finite minimum P values in [0,1] and alpha in (0,1).")
  }
  factors <- seq_along(minimum_p)
  # Strict decisions match P < alpha. M(k) is distinct from the factor k:
  # choose the smallest k with #{p_min < alpha/k} <= k (Tarone, 1990).
  counts <- findInterval(alpha / factors, sort(minimum_p), left.open = TRUE)
  factor <- factors[which(counts <= factors)[1]]
  threshold <- alpha / factor
  testable <- minimum_p < threshold
  list(factor = factor, threshold = threshold, testable = testable,
       n_testable = sum(testable), union_bound = sum(testable) * threshold)
}


summarise_event_all_go <- function(event_go_df, total_target_events, total_other_events, universe, alpha = 0.05) {
  required <- c("go_ids", "go_aspects", "go_terms", "n_background_families")
  if (!identical(names(universe), required) || !nrow(universe) || anyNA(universe) || anyDuplicated(universe$go_ids)) {
    stop("Invalid frozen event GO universe.")
  }
  totals <- c(total_target_events, total_other_events)
  if (any(!is.finite(totals)) || any(totals < 0 | totals != floor(totals))) stop("Invalid event totals.")
  out <- universe[, c("go_ids", "go_aspects", "go_terms"), drop = FALSE]
  positions <- match(event_go_df$go_ids, out$go_ids)
  if (anyNA(positions) || anyNA(event_go_df$is_target)) stop("Event annotation is outside the frozen GO universe.")
  out$n_change_in_target_in_go <- tabulate(positions[event_go_df$is_target], nbins = nrow(out))
  out$n_change_out_target_in_go <- tabulate(positions[!event_go_df$is_target], nbins = nrow(out))
  out$n_change_in_target_out_go <- total_target_events - out$n_change_in_target_in_go
  out$n_change_out_target_out_go <- total_other_events - out$n_change_out_target_in_go
  if (any(out$n_change_in_target_out_go < 0 | out$n_change_out_target_out_go < 0)) {
    stop("GO counts exceed event totals; duplicate event annotations are not allowed.")
  }
  # Reuse the legacy exact estimates for its observed GO rows. Zero-target rows
  # have one-sided P=1 and remain in the fixed hypothesis family.
  legacy <- summarise_go_enrichment(event_go_df, total_target_events, total_other_events, alpha)$all
  out$odds_ratio <- ifelse(out$n_change_in_target_in_go == 0 & out$n_change_out_target_in_go > 0 &
    total_target_events > 0 & total_other_events > 0 & out$n_change_out_target_in_go < sum(totals), 0, NA_real_)
  out$p_value <- rep(1, nrow(out))
  out$orthogroup_in_target <- rep("", nrow(out))
  idx <- match(legacy$go_ids, out$go_ids)
  if (anyNA(idx)) stop("Observed GO is outside the frozen hypothesis family.")
  out[idx, c("odds_ratio", "p_value", "orthogroup_in_target")] <- legacy[, c("odds_ratio", "p_value", "orthogroup_in_target"), drop = FALSE]
  out$p_value_adjusted <- p.adjust(out$p_value, "BH")
  successes <- out$n_change_in_target_in_go + out$n_change_out_target_in_go
  max_overlap <- pmin(total_target_events, successes)
  out$minimum_attainable_log_p <- dhyper(max_overlap, successes, sum(totals) - successes,
                                        total_target_events, log = TRUE)
  out$minimum_attainable_p <- exp(out$minimum_attainable_log_p)
  if (any(out$minimum_attainable_p > out$p_value + 1e-12)) stop("Minimum attainable P exceeds observed P.")
  screen <- tarone_testability(out$minimum_attainable_p, alpha)
  out$tarone_testable <- screen$testable
  out$tarone_rejected <- out$tarone_testable & out$p_value < screen$threshold
  out$p_value_bonferroni <- pmin(1, out$p_value * nrow(out))
  out$bonferroni_rejected <- out$p_value < alpha / nrow(out)
  out <- out[order(out$p_value_adjusted, out$p_value, out$go_ids), , drop = FALSE]
  rownames(out) <- NULL
  list(all = out, significant = out[out$p_value_adjusted < alpha, , drop = FALSE],
       tarone_significant = out[out$tarone_rejected, , drop = FALSE], screen = screen)
}


# Native-output screening only: branch flags are not target/background LRTs.
read_cafe_root_branch <- function(path) {
  con <- file(path, "r"); on.exit(close(con))
  tree <- ""
  repeat {
    line <- readLines(con, n = 1, warn = FALSE)
    if (!length(line)) break
    if (nzchar(tree) || grepl("^\\s*TREE\\s+\\S+\\s*=", line, perl = TRUE, ignore.case = TRUE)) {
      tree <- paste0(tree, line)
      if (grepl(";", line, fixed = TRUE)) break
    }
  }
  match <- regmatches(tree, regexec("\\)(<\\d+>)\\*?_\\d+(?::[0-9eE+.-]+)?;\\s*$", tree, perl = TRUE))[[1]]
  if (length(match) != 2L) stop("Cannot identify the root in the native CAFE ASR tree.")
  match[2]
}

read_cafe_branch_families <- function(changes, probabilities, family_results, family_ids, target, root) {
  normalize_ids <- function(x, label) {
    if (names(x)[1] == "#FamilyID") names(x)[1] <- "FamilyID"
    if (!"FamilyID" %in% names(x) || anyDuplicated(names(x)) || anyNA(x$FamilyID) ||
        anyDuplicated(x$FamilyID) || any(!nzchar(x$FamilyID))) stop("Invalid FamilyID/header in ", label)
    x
  }
  changes <- normalize_ids(changes, "changes")
  probabilities <- normalize_ids(probabilities, "branch probabilities")
  family_results <- normalize_ids(family_results, "family results")
  branches <- setdiff(names(changes), "FamilyID")
  if (!root %in% branches || !target %in% branches || target == root ||
      !setequal(names(changes), names(probabilities))) stop("Native CAFE branch columns/root/target disagree.")
  if (!"pvalue" %in% names(family_results) || !is.numeric(family_results$pvalue) ||
      any(!is.finite(family_results$pvalue)) || any(family_results$pvalue < 0 | family_results$pvalue > 1)) {
    stop("Native family results require finite pvalue values between 0 and 1.")
  }
  if (!setequal(changes$FamilyID, family_results$FamilyID) ||
      !all(probabilities$FamilyID %in% changes$FamilyID) ||
      !length(family_ids) || anyDuplicated(family_ids) || !all(family_ids %in% changes$FamilyID)) {
    stop("Native CAFE family tables/GO family universe disagree.")
  }
  if (!all(vapply(changes[branches], is.numeric, logical(1))) ||
      any(!is.finite(as.matrix(changes[branches]))) ||
      any(as.matrix(changes[branches]) != trunc(as.matrix(changes[branches]))) ||
      any(changes[[root]] != 0)) stop("Native CAFE changes must be integer-valued with zero root change.")
  nonroot <- setdiff(branches, root)
  # Missing rows for non-significant families are normal CAFE output. Missing
  # entries inside a reported row are not evidence of absent changes.
  if (nrow(probabilities) && (!all(vapply(probabilities[nonroot], is.numeric, logical(1))) ||
      any(!is.finite(as.matrix(probabilities[nonroot]))) ||
      any(as.matrix(probabilities[nonroot]) < 0 | as.matrix(probabilities[nonroot]) > 1) ||
      any(!is.na(probabilities[[root]])))) stop("Incomplete or invalid native branch-probability row.")
  ci <- match(family_ids, changes$FamilyID)
  pi <- match(family_ids, probabilities$FamilyID)
  fi <- match(family_ids, family_results$FamilyID)
  result <- data.frame(FamilyID = family_ids, family_p_value = family_results$pvalue[fi],
    target_change = changes[[target]][ci], branch_reported = !is.na(pi),
    target_branch_probability = probabilities[[target]][pi],
    target_flagged = NA, n_other_flagged = NA_integer_, other_flagged_branches = NA_character_)
  reported <- which(result$branch_reported)
  if (length(reported)) {
    p_rows <- pi[reported]
    c_rows <- ci[reported]
    is_flagged <- function(branch) probabilities[[branch]][p_rows] < 0.05 & changes[[branch]][c_rows] != 0
    result$target_flagged[reported] <- is_flagged(target)
    other <- setdiff(nonroot, target)
    positions <- lapply(other, function(branch) which(is_flagged(branch)))
    # Group flagged branches by family, retaining native branch order.
    groups <- factor(unlist(positions, use.names = FALSE), levels = seq_along(reported))
    flagged <- split(rep(other, lengths(positions)), groups)
    result$n_other_flagged[reported] <- lengths(flagged)
    result$other_flagged_branches[reported] <- vapply(flagged, paste, character(1), collapse = ", ")
  }
  result$direction <- ifelse(result$target_change > 0, "increase",
    ifelse(result$target_change < 0, "decrease", "unchanged"))
  result
}

select_cafe_branch_families <- function(families, alpha, direction) {
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1 ||
      !direction %in% c("increase", "decrease", "both")) stop("Invalid family alpha or direction.")
  # These are CAFE's existing family-wide P values, not branch contrasts.
  families$family_p_value_adjusted <- p.adjust(families$family_p_value, "BH")
  family_pass <- families$family_p_value_adjusted < alpha
  if (any(family_pass & !families$branch_reported)) {
    stop("A BH-selected family has no native branch report; provide complete CAFE branch results before GO screening.")
  }
  sign_matches <- if (direction == "both") families$target_change != 0 else families$direction == direction
  families$selected <- family_pass & families$target_flagged & families$n_other_flagged == 0 & sign_matches
  families$selection_status <- ifelse(!family_pass, "family_not_significant",
    ifelse(!families$target_flagged, "target_not_flagged",
      ifelse(families$n_other_flagged != 0, "other_branches_flagged",
        ifelse(!sign_matches, "direction_not_requested", "selected"))))
  families
}

summarise_family_go <- function(families, annotations, candidate_go, alpha = 0.05) {
  tested <- families
  selected <- tested$FamilyID[tested$selected]
  positions <- match(annotations$FamilyID, tested$FamilyID)
  matched <- !is.na(positions)
  families_by_go <- split(positions[matched], annotations$go_ids[matched])
  out <- candidate_go[, c("go_ids", "go_aspects", "go_terms"), drop = FALSE]
  for (col in c("n_selected_in_go", "n_background_in_go", "n_selected_out_go", "n_background_out_go")) out[[col]] <- integer(nrow(out))
  out$odds_ratio <- rep(NA_real_, nrow(out))
  out$p_value <- rep(1, nrow(out))
  out$orthogroup_in_target <- rep("", nrow(out))
  for (i in seq_len(nrow(out))) {
    # Each family counts once per term. Row order determines the reported IDs.
    idx <- sort(unique(families_by_go[[out$go_ids[i]]]))
    flagged <- tested$selected[idx]
    a <- sum(flagged)
    b <- sum(!flagged)
    c <- length(selected) - a
    d <- nrow(tested) - length(selected) - b
    out[i, c("n_selected_in_go", "n_background_in_go", "n_selected_out_go", "n_background_out_go")] <- list(a, b, c, d)
    if (length(selected) > 0 && length(selected) < nrow(tested) && a + b > 0 && c + d > 0) {
      fit <- fisher.test(matrix(c(a, b, c, d), nrow = 2), alternative = "greater")
      out$p_value[i] <- fit$p.value
      out$odds_ratio[i] <- unname(fit$estimate)
    }
    out$orthogroup_in_target[i] <- paste(tested$FamilyID[idx[flagged]], collapse = ", ")
  }
  out$p_value_adjusted <- p.adjust(out$p_value, "BH")
  out <- out[order(out$p_value_adjusted, out$p_value, out$go_ids), , drop = FALSE]
  list(all = out, significant = out[out$p_value_adjusted < alpha, , drop = FALSE])
}

# Input
args <- commandArgs(trailingOnly = TRUE)
if (length(args) && args[1] == "--freeze-event-go-universe") {
  if (length(args) != 7) stop("Usage: --freeze-event-go-universe change.tsv orthogroups.tsv annotation.tsv universe.tsv BP,MF,CC annotation_species")
  freeze_event_go_universe(args[2], args[3], args[4], args[5], strsplit(args[6], ",", fixed = TRUE)[[1]], args[7])
  cat("Fixed event GO universe written without selecting a target, direction or branch flags.\n")
  quit(save = "no", status = 0)
}
if (length(args) < 8) {
  stop("Usage: Rscript cafe_go_enrichment.r Gamma_change.tab Gamma_branch_probabilities.tab gene_id_file go_annotation_file outdir target_branch change_direction go_category [event|event_all_go|cafe_branch_flags|cafe_branch_flags_all_go] [family_alpha] [annotation_species] [fixed_event_go_universe.tsv]")
}
outdir <- args[5]
target_branch <- args[6]
direction <- args[7]
go_category <- strsplit(args[8], ",")[[1]]

go_method <- if (length(args) >= 9) args[9] else "event"
if (!go_method %in% c("event", "event_all_go", "cafe_branch_flags", "cafe_branch_flags_all_go")) stop("Invalid GO method: ", go_method)
if (go_method == "event") {
  warning("Legacy event GO analysis selects hypotheses after observing target events and repeats families across branches; adjusted P values are exploratory. Use cafe_branch_flags_all_go for a fixed GO universe and one observation per family.", call. = FALSE)
}
if (go_method == "event_all_go") {
  if (length(args) != 12 || !nzchar(args[12])) stop("event_all_go requires an explicitly frozen GO universe as argument 12.")
  warning("Fixed GO event sensitivity analysis still repeats families across branches; Tarone error bounds assume calibrated conditional event tests. This is not a branch-rate contrast.", call. = FALSE)
}
if (go_method %in% c("event", "event_all_go", "cafe_branch_flags", "cafe_branch_flags_all_go")) {
  if (!direction %in% c("increase", "decrease", "both") || grepl("[/\\\\]", target_branch)) {
    stop("Invalid native GO direction or target branch.")
  }
  # Invalidate published summaries before reading or validating new inputs.
  # Other evidence remains available for a subsequent corrected request.
  result_names <- paste0("enrichment_significant_", direction, "_", target_branch,
    c("_all_go.tsv", "_significant_go.tsv"))
  if (go_method %in% c("cafe_branch_flags", "cafe_branch_flags_all_go")) {
    result_names <- c("family_branch_flags.tsv", "branch_flags_metadata.tsv", result_names)
  }
  if (go_method == "event_all_go") {
    if (direction == "both") stop("event_all_go requires one direction per invocation.")
    result_names <- c(paste0("enrichment_significant_", direction, "_", target_branch,
                            c("_all_go.tsv", "_significant_go.tsv", "_tarone_significant_go.tsv")),
                      "event_all_go_metadata.tsv")
    if (basename(args[12]) %in% result_names &&
        normalizePath(dirname(args[12]), mustWork = FALSE) == normalizePath(outdir, mustWork = FALSE)) {
      stop("Frozen GO input must not alias an output table.")
    }
  }
  # Expand a leading tilde, but treat directory and branch names literally.
  unlink(file.path(path.expand(outdir), result_names), expand = FALSE)
}
validated_tables <- validate_event_cafe_tables(read_tsv_base(args[1]), read_tsv_base(args[2], na = c("N/A")))
change_df <- validated_tables$changes
branch_probabilities_df <- validated_tables$probabilities
native_branch_probabilities_df <- branch_probabilities_df
orthogroup_df <- read_tsv_base(args[3])
ref_annotation_df <- read_tsv_base(args[4])
family_alpha <- if (length(args) >= 10) suppressWarnings(as.numeric(args[10])) else 0.05
if (go_method != "event" && (length(family_alpha) != 1 || !is.finite(family_alpha) || family_alpha <= 0 || family_alpha >= 1)) {
  stop("family_alpha must be between 0 and 1.")
}
p_value_threshold <- 0.05

target_branch_id <- resolve_target_branch_id(target_branch, colnames(change_df))
go_ref_sp <- resolve_go_reference_species(args[4], setdiff(colnames(orthogroup_df), "Orthogroup"),
  if (length(args) >= 11) args[11] else "")
if (!all(go_category %in% c("BP", "MF", "CC"))) {
  stop("Invalid GO category specified. Valid categories are 'BP', 'MF', or 'CC'. Use comma to separate multiple categories.")
}
if (!dir.exists(outdir)) {
  dir.create(outdir, recursive = TRUE)
}

# Identify significant increase/decrease events from CAFE output
if (colnames(branch_probabilities_df)[1] == "#FamilyID") {
  colnames(branch_probabilities_df)[1] <- "FamilyID"
}
branch_probabilities_df <- branch_probabilities_df[, colnames(change_df), drop = FALSE]
original_colnames <- colnames(branch_probabilities_df)
value_cols <- setdiff(original_colnames, "FamilyID")

branch_probabilities_df$.ord <- seq_len(nrow(branch_probabilities_df))
merged_df <- merge(
  branch_probabilities_df,
  change_df,
  by = "FamilyID",
  all.x = TRUE,
  sort = FALSE,
  suffixes = c("_prob", "_change")
)
merged_df <- merged_df[order(merged_df$.ord), , drop = FALSE]

significant_change_df <- data.frame(FamilyID = merged_df$FamilyID, stringsAsFactors = FALSE)
for (col in value_cols) {
  prob_col <- paste0(col, "_prob")
  change_col <- paste0(col, "_change")
  prob_vec <- merged_df[[prob_col]]
  change_vec <- merged_df[[change_col]]
  significant_change_df[[col]] <- ifelse(
    prob_vec >= 0.05,
    0,
    ifelse(change_vec > 0, 1, ifelse(change_vec < 0, -1, 0))
  )
}

keep_cols <- c(
  "FamilyID",
  value_cols[!vapply(value_cols, function(col) all(is.na(significant_change_df[[col]])), logical(1))]
)
significant_change_df <- significant_change_df[, keep_cols, drop = FALSE]
value_cols <- setdiff(colnames(significant_change_df), "FamilyID")

if (direction == "increase") {
  for (col in value_cols) {
    significant_change_df[[col]] <- ifelse(significant_change_df[[col]] == 1, 1, 0)
  }
} else if (direction == "decrease") {
  for (col in value_cols) {
    significant_change_df[[col]] <- ifelse(significant_change_df[[col]] == -1, 1, 0)
  }
} else if (direction == "both" && go_method != "event") {
  for (col in value_cols) significant_change_df[[col]] <- abs(significant_change_df[[col]])
} else {
  stop("Invalid direction. Use 'increase' or 'decrease' (or 'both' with cafe_branch_flags).")
}

if (length(value_cols) > 0) {
  row_totals <- rowSums(significant_change_df[, value_cols, drop = FALSE])
  significant_change_df <- significant_change_df[!is.na(row_totals) & row_totals > 0, , drop = FALSE]
}

write_tsv_base(significant_change_df, file.path(outdir, paste0("orthogroup_table_significant_", direction, ".tsv")))


# Output orthogroups with significant increase/decrease in target branch
if (!target_branch_id %in% colnames(significant_change_df) && go_method != "event") {
  # No CAFE-significant target events means an empty legacy GO candidate set;
  # it must not prevent the native-output family screen.
  significant_change_df[[target_branch_id]] <- rep(0, nrow(significant_change_df))
}
if (!target_branch_id %in% colnames(significant_change_df)) {
  stop("Target branch column was removed after filtering NA-only columns: ", target_branch_id)
}
target_significant_df <- significant_change_df[significant_change_df[[target_branch_id]] == 1, c("FamilyID"), drop = FALSE]
target_significant_df <- merge(target_significant_df, orthogroup_df, by.x = "FamilyID", by.y = "Orthogroup", all.x = TRUE, sort = FALSE)
if (!go_ref_sp %in% colnames(target_significant_df)) {
  target_significant_df[[go_ref_sp]] <- rep(NA_character_, nrow(target_significant_df))
}
target_significant_df <- target_significant_df[, c("FamilyID", go_ref_sp), drop = FALSE]
target_significant_df <- explode_rows(target_significant_df, go_ref_sp, sep = ", ")
colnames(target_significant_df)[colnames(target_significant_df) == go_ref_sp] <- "gene_id"

orthogroup_significant_df <- merge(target_significant_df, ref_annotation_df, by = "gene_id", all.x = TRUE, sort = FALSE)
for (col in c("sprot_best", "sprot_recname")) {
  if (!col %in% colnames(orthogroup_significant_df)) {
    orthogroup_significant_df[[col]] <- rep(NA_character_, nrow(orthogroup_significant_df))
  }
}
orthogroup_significant_df <- orthogroup_significant_df[, c("FamilyID", "gene_id", "sprot_best", "sprot_recname"), drop = FALSE]
orthogroup_significant_df <- summarise_orthogroup_targets(orthogroup_significant_df)
write_tsv_base(orthogroup_significant_df, file.path(outdir, paste0("orthogroup_significant_", direction, "_", target_branch, ".tsv")))


# Link orthogroup with GO terms
if (!go_ref_sp %in% colnames(orthogroup_df)) {
  stop("Reference species column was not found in orthogroup table: ", go_ref_sp)
}
orthogroup_map_df <- orthogroup_df[, c("Orthogroup", go_ref_sp), drop = FALSE]
orthogroup_map_df <- explode_rows(orthogroup_map_df, go_ref_sp, sep = ", ")
colnames(orthogroup_map_df)[colnames(orthogroup_map_df) == "Orthogroup"] <- "FamilyID"
colnames(orthogroup_map_df)[colnames(orthogroup_map_df) == go_ref_sp] <- "gene_id"

for (col in c("gene_id", "sprot_recname", "go_ids", "go_aspects", "go_terms")) {
  if (!col %in% colnames(ref_annotation_df)) {
    ref_annotation_df[[col]] <- rep(NA_character_, nrow(ref_annotation_df))
  }
}
ref_annotation_df <- ref_annotation_df[, c("gene_id", "sprot_recname", "go_ids", "go_aspects", "go_terms"), drop = FALSE]
ref_annotation_df <- normalise_go_annotations(ref_annotation_df)
ref_annotation_df <- ref_annotation_df[ref_annotation_df$go_aspects %in% go_category, , drop = FALSE]

orthogroup_go_df <- merge(orthogroup_map_df, ref_annotation_df, by = "gene_id", all.x = TRUE, sort = FALSE)
orthogroup_go_df <- orthogroup_go_df[!is.na(orthogroup_go_df$go_ids), c("FamilyID", "go_ids", "go_aspects", "go_terms"), drop = FALSE]
orthogroup_go_df <- unique(orthogroup_go_df)
if (nrow(orthogroup_go_df) > 0) {
  orthogroup_go_df <- orthogroup_go_df[order(orthogroup_go_df$FamilyID, orthogroup_go_df$go_ids), , drop = FALSE]
}


# GO enrichment analysis
if (go_method %in% c("cafe_branch_flags", "cafe_branch_flags_all_go")) {
  if (!grepl("_change\\.tab$", args[1])) stop("cafe_branch_flags requires a native *_change.tab input path.")
  cafe_prefix <- sub("_change\\.tab$", "", args[1])
  expected_probabilities <- paste0(cafe_prefix, "_branch_probabilities.tab")
  if (!file.exists(expected_probabilities) ||
      normalizePath(args[2], mustWork = TRUE) != normalizePath(expected_probabilities, mustWork = TRUE)) {
    stop("cafe_branch_flags requires the matching native *_branch_probabilities.tab file from the change-file prefix.")
  }
  family_file <- paste0(cafe_prefix, "_family_results.txt")
  asr_file <- paste0(cafe_prefix, "_asr.tre")
  if (!all(file.exists(c(family_file, asr_file)))) stop("cafe_branch_flags requires native *_family_results.txt and *_asr.tre files.")
  metadata <- unique(orthogroup_go_df[, c("go_ids", "go_aspects", "go_terms"), drop = FALSE])
  if (anyNA(metadata) || anyDuplicated(metadata$go_ids)) stop("GO IDs require consistent, nonmissing aspect and term metadata.")
  family_ids <- intersect(change_df$FamilyID, orthogroup_go_df$FamilyID)
  native <- read_cafe_branch_families(change_df, native_branch_probabilities_df,
    read_tsv_base(family_file, na = c("N/A", "NA")), family_ids, target_branch_id, read_cafe_root_branch(asr_file))
  # Fix the all-GO hypothesis set from the annotated background, independently
  # of observed changes, branch flags, direction and family significance.
  background_go <- unique(orthogroup_go_df[orthogroup_go_df$FamilyID %in% family_ids,
    c("go_ids", "go_aspects", "go_terms"), drop = FALSE])
  families <- select_cafe_branch_families(native, family_alpha, direction)
  write_tsv_base(families, file.path(outdir, "family_branch_flags.tsv"))
  directions <- if (direction == "both") c("increase", "decrease") else direction
  go_parts <- lapply(directions, function(d) {
    # Preserve the legacy tested GO IDs for each direction, before the native-output family screen.
    signed_ids <- change_df$FamilyID[if (d == "increase") change_df[[target_branch_id]] > 0 else change_df[[target_branch_id]] < 0]
    candidate_ids <- intersect(target_significant_df$FamilyID, signed_ids)
    candidate_go <- unique(orthogroup_go_df[orthogroup_go_df$FamilyID %in% candidate_ids,
      c("go_ids", "go_aspects", "go_terms"), drop = FALSE])
    if (go_method == "cafe_branch_flags_all_go") candidate_go <- background_go
    selected <- select_cafe_branch_families(native, family_alpha, d)
    out <- summarise_family_go(selected, orthogroup_go_df, candidate_go, p_value_threshold)
    out$all$direction <- rep(d, nrow(out$all))
    out$significant$direction <- rep(d, nrow(out$significant))
    out
  })
  go_out <- list(all = do.call(rbind, lapply(go_parts, `[[`, "all")),
                 significant = do.call(rbind, lapply(go_parts, `[[`, "significant")))
  if (go_method == "cafe_branch_flags_all_go") {
    # One correction across the requested directions, including zero-hit terms.
    go_out$all$p_value_adjusted <- p.adjust(go_out$all$p_value, "BH")
    go_out$significant <- go_out$all[go_out$all$p_value_adjusted < p_value_threshold, , drop = FALSE]
  }
  write_tsv_base(data.frame(
    method = go_method, family_alpha = family_alpha, family_adjustment = "BH_native_family_pvalues_before_branch_screening",
    n_tested_families = nrow(families), n_selected_families = sum(families$selected),
    n_go_tests = nrow(go_out$all), go_scope = if (go_method == "cafe_branch_flags_all_go") "all_annotated_background_go" else "legacy_target_observed_go_per_direction",
    interpretation = if (go_method == "cafe_branch_flags_all_go") "exploratory_fixed_go_universe_native_flags_not_a_rate_contrast" else "exploratory_target_restricted_native_flags_not_a_rate_contrast",
    branch_probability_cutoff = 0.05, other_branch_rule = "no_flagged_change_of_either_sign",
    n_families_without_branch_report = sum(!families$branch_reported),
    target_branch = target_branch_id, direction = direction,
    go_category = paste(go_category, collapse = ","), go_adjustment = if (go_method == "cafe_branch_flags_all_go") "BH_all_requested_directions" else "BH_per_direction"
  ), file.path(outdir, "branch_flags_metadata.tsv"))
  write_tsv_base(go_out$all, file.path(outdir, paste0("enrichment_significant_", direction, "_", target_branch, "_all_go.tsv")))
  write_tsv_base(go_out$significant, file.path(outdir, paste0("enrichment_significant_", direction, "_", target_branch, "_significant_go.tsv")))
  cat("cafe_branch_flags: selected", sum(families$selected), "families using native output flags; see docs/go-enrichment.md.\n")
  quit(save = "no", status = 0)
}
all_families_with_go <- intersect(significant_change_df$FamilyID, orthogroup_go_df$FamilyID)
target_families_with_go <- intersect(significant_change_df$FamilyID[significant_change_df[[target_branch_id]] == 1], all_families_with_go)

if (length(target_families_with_go) == 0 && go_method != "event_all_go") {
  stop("No significant families with GO annotation in the target branch: ", target_branch_id)
}

event_df <- significant_change_df[significant_change_df$FamilyID %in% all_families_with_go, , drop = FALSE]
event_df <- pivot_longer_base(event_df, "FamilyID")
event_df <- event_df[event_df$is_change == 1, , drop = FALSE]
event_df$is_target <- (event_df$branch == target_branch_id)

target_events <- event_df[event_df$is_target, , drop = FALSE]
other_events <- event_df[!event_df$is_target, , drop = FALSE]
total_target_events <- nrow(target_events)
total_other_events <- nrow(other_events)

if (total_target_events == 0 && go_method != "event_all_go") {
  stop("No change events in the target branch after filtering.")
}
if (total_other_events == 0 && go_method != "event_all_go") {
  stop("No change events in other branches after filtering.")
}

event_go_df <- merge(event_df, orthogroup_go_df, by = "FamilyID", all.x = TRUE, sort = FALSE)
event_go_df <- event_go_df[!is.na(event_go_df$go_ids), , drop = FALSE]

if (go_method == "event_all_go") {
  frozen <- read_tsv_base(args[12])
  expected <- event_go_universe(orthogroup_go_df, change_df$FamilyID)
  rownames(frozen) <- NULL
  if (!identical(frozen, expected)) stop("Frozen GO universe does not match the eligible families and annotation.")
  go_out <- summarise_event_all_go(event_go_df, total_target_events, total_other_events, frozen, p_value_threshold)
  write_tsv_base(go_out$all, file.path(outdir, paste0("enrichment_significant_", direction, "_", target_branch, "_all_go.tsv")))
  write_tsv_base(go_out$significant, file.path(outdir, paste0("enrichment_significant_", direction, "_", target_branch, "_significant_go.tsv")))
  write_tsv_base(go_out$tarone_significant, file.path(outdir, paste0("enrichment_significant_", direction, "_", target_branch, "_tarone_significant_go.tsv")))
  write_tsv_base(data.frame(method = go_method, target_branch = target_branch_id, direction = direction,
    annotation_species = go_ref_sp, go_category = paste(go_category, collapse = ","), alpha = p_value_threshold,
    go_scope = "all_annotated_cafe_eligible_background_go", fixed_go_universe = normalizePath(args[12], mustWork = TRUE),
    n_background_go = nrow(frozen), n_background_families = length(intersect(change_df$FamilyID, orthogroup_go_df$FamilyID)),
    total_target_events = total_target_events, total_other_events = total_other_events,
    n_BH_significant = nrow(go_out$significant), n_Bonferroni_significant = sum(go_out$all$bonferroni_rejected),
    tarone_variant = "Tarone_1990_min_k_with_M(k)_le_k_strict_pmin_and_P", tarone_factor = go_out$screen$factor,
    n_tarone_testable = go_out$screen$n_testable, tarone_threshold = go_out$screen$threshold,
    n_tarone_significant = nrow(go_out$tarone_significant), tarone_union_bound = go_out$screen$union_bound,
    interpretation = "exploratory_fixed_go_event_counts_not_a_rate_contrast",
    error_bound_assumption = "valid_conditional_event_tests; repeated_families_not_repaired_by_multiplicity_correction"
  ), file.path(outdir, "event_all_go_metadata.tsv"))
  cat("Fixed-universe event GO and Tarone sensitivity completed.\n")
  quit(save = "no", status = 0)
}

go_out <- summarise_go_enrichment(
  event_go_df = event_go_df,
  total_target_events = total_target_events,
  total_other_events = total_other_events,
  p_value_threshold = p_value_threshold
)

write_tsv_base(go_out$all, file.path(outdir, paste0("enrichment_significant_", direction, "_", target_branch, "_all_go.tsv")))
write_tsv_base(go_out$significant, file.path(outdir, paste0("enrichment_significant_", direction, "_", target_branch, "_significant_go.tsv")))

cat(as.character(Sys.time()), "cafe_go_enrichment.r completed successfully. Exiting\n")
