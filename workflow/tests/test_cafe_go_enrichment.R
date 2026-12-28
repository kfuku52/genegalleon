# Run from the repository root in a GeneGalleon container.
e <- new.env()
for (x in parse('workflow/support/cafe_go_enrichment.r')) {
  if (is.call(x) && as.character(x[[1]]) %in% c('<-', '=') &&
      is.call(x[[3]]) && identical(x[[3]][[1]], as.name('function'))) eval(x, e)
}
expect_error <- function(expr) stopifnot(inherits(tryCatch(force(expr), error = identity), 'error'))

stopifnot(e$resolve_go_reference_species('Arabidopsis_thaliana_annotation.tsv', 'Arabidopsis_thaliana') == 'Arabidopsis_thaliana',
  e$resolve_go_reference_species('Arabidopsis_thaliana.annotation.tsv', 'Arabidopsis_thaliana') == 'Arabidopsis_thaliana',
  e$resolve_go_reference_species('any-name.tsv', 'Arabidopsis_thaliana', 'Arabidopsis_thaliana') == 'Arabidopsis_thaliana')
expect_error(e$resolve_go_reference_species('other_annotation.tsv', 'Arabidopsis_thaliana'))
expect_error(e$resolve_go_reference_species('Arabidopsis_annotation.tsv', c('Arabidopsis_thaliana', 'Arabidopsis_lyrata')))

# Native Swiss-Prot and legacy annotation cells describe the same GO records.
ann_native <- data.frame(gene_id='g1', go_ids='GO:0000001;GO:0000002;GO:0000003',
  go_aspects='C;C;F', go_terms='first; second; function')
ann_legacy <- transform(ann_native, go_ids='GO:0000001; GO:0000002; GO:0000003', go_aspects='CC; CC; MF')
normal <- e$normalise_go_annotations(ann_native)
stopifnot(identical(normal, e$normalise_go_annotations(ann_legacy)),
  identical(normal$go_aspects,c('CC','CC','MF')), nrow(normal)==3)
expect_error(e$normalise_go_annotations(transform(ann_native,go_aspects='C;F')))

# Existing family-wide P values are adjusted before branch/sign screening.
ids <- c('gain','loss','broad','mixed','flat','background','unreported')
changes <- data.frame(FamilyID=ids,check.names=FALSE)
changes[['A<1>']] <- c(3,-3,3,-3,0,1,1)
changes[['B<2>']] <- c(0,0,4,4,0,0,0)
changes[['C<3>']] <- 0L; changes[['<4>']] <- 0L; changes[['<5>']] <- 0L
prob <- changes[1:6,]; prob[-1] <- .9
prob[['A<1>']] <- .01; prob[['B<2>']][3:4] <- .01; prob[['<4>']] <- NA_real_
fam <- data.frame(FamilyID=ids,pvalue=c(.001,.002,.001,.001,.001,.9,.8))
native <- e$read_cafe_branch_families(changes,prob,fam,ids,'A<1>','<4>')
inc <- e$select_cafe_branch_families(native,.05,'increase')
dec <- e$select_cafe_branch_families(native,.05,'decrease')
both <- e$select_cafe_branch_families(native,.05,'both')
stopifnot(identical(inc$FamilyID[inc$selected],'gain'),identical(dec$FamilyID[dec$selected],'loss'),
  setequal(both$FamilyID[both$selected],c('gain','loss')),
  identical(both$family_p_value_adjusted,p.adjust(fam$pvalue,'BH')),
  identical(inc$family_p_value_adjusted,dec$family_p_value_adjusted),
  both$selection_status[both$FamilyID=='mixed']=='other_branches_flagged',
  is.na(both$n_other_flagged[both$FamilyID=='unreported']),!both$selected[7])
bad <- native; bad$family_p_value[7] <- .0001
expect_error(e$select_cafe_branch_families(bad,.05,'both'))
bad <- prob; bad[['B<2>']][1] <- NA_real_
expect_error(e$read_cafe_branch_families(changes,bad,fam,ids,'A<1>','<4>'))
bad <- prob; bad[['<4>']] <- 0
expect_error(e$read_cafe_branch_families(changes,bad,fam,ids,'A<1>','<4>'))
bad <- fam; bad$pvalue[1] <- NaN
expect_error(e$read_cafe_branch_families(changes,prob,bad,ids,'A<1>','<4>'))
expect_error(e$read_cafe_branch_families(changes,rbind(prob,prob[1,]),fam,ids,'A<1>','<4>'))
expect_error(e$read_cafe_branch_families(changes,prob,fam[-1,],ids,'A<1>','<4>'))
expect_error(e$read_cafe_branch_families(changes,prob,fam,ids,'<4>','<4>'))
none_reported <- e$read_cafe_branch_families(changes,prob[0,],transform(fam,pvalue=1),ids,'A<1>','<4>')
stopifnot(!any(e$select_cafe_branch_families(none_reported,.05,'both')$selected))
asr <- tempfile(); writeLines(c('#nexus','BEGIN TREES;',
  ' TREE family = ((A<1>_9:1,B<2>_3:1)<5>_4:1,C<3>_4:2)<4>_4;','END;'),asr)
stopifnot(e$read_cafe_root_branch(asr)=='<4>'); unlink(asr)
# One row per family; rejected candidate GO terms retain P=1.
ann <- data.frame(FamilyID=ids,go_ids=paste0('GO:',seq_along(ids)),go_aspects='BP',go_terms=ids)
candidate <- unique(ann[,c('go_ids','go_aspects','go_terms')])
g <- e$summarise_family_go(inc,rbind(ann,ann),candidate)
stopifnot(setequal(g$all$go_ids,candidate$go_ids),g$all$n_selected_in_go[g$all$go_ids=='GO:1']==1,
  all(g$all$p_value[g$all$go_ids!='GO:1']==1))
none <- inc; none$selected <- FALSE
g0 <- e$summarise_family_go(none,ann,candidate)
stopifnot(nrow(g0$all)==7,all(g0$all$p_value==1),nrow(g0$significant)==0,
  nrow(e$summarise_family_go(inc,ann,candidate[0,])$all)==0)

# Legacy default remains unchanged, including its original GO filtering rule.
events <- data.frame(FamilyID = paste0('F', 1:100), is_target = c(rep(TRUE, 10), rep(FALSE, 90)))
rows <- events[c(1:4, 11:16), ]; rows$go_ids <- 'GO:T'; rows$go_aspects <- 'BP'; rows$go_terms <- 'target'
common <- events; common$go_ids <- 'GO:C'; common$go_aspects <- 'BP'; common$go_terms <- 'common'
rows <- rbind(rows, common)
for (i in 1:8) {
  z <- events[17+i, ]; z$go_ids <- paste0('GO:O', i); z$go_aspects <- 'BP'; z$go_terms <- paste0('other', i)
  rows <- rbind(rows, z)
}
legacy <- e$summarise_go_enrichment(rows, 10, 90, .05)
stopifnot(nrow(legacy$all) == 2, abs(legacy$all$p_value_adjusted[legacy$all$go_ids == 'GO:T'] - .01644975288516) < 1e-12)

# Fixed background GO universe retains the eight zero-hit hypotheses. Families
# count once even when annotations are duplicated; known BH result is non-significant.
fixed_ann <- rows[, c('FamilyID', 'go_ids', 'go_aspects', 'go_terms')]
fixed_families <- data.frame(FamilyID=events$FamilyID, selected=events$is_target)
fixed_go <- unique(fixed_ann[, c('go_ids', 'go_aspects', 'go_terms')])
fixed <- e$summarise_family_go(fixed_families, rbind(fixed_ann, fixed_ann), fixed_go)
stopifnot(nrow(fixed$all)==10, nrow(fixed$significant)==0,
  abs(fixed$all$p_value_adjusted[fixed$all$go_ids=='GO:T'] - .0822487644258) < 1e-12,
  fixed$all$n_selected_in_go[fixed$all$go_ids=='GO:T']==4)

cat('CAFE GO native-output selection and legacy numerical regressions passed\n')

# Eight-argument legacy CLI and explicit event mode must remain equivalent,
# without any of the new native-comparison input files being present.
root <- normalizePath('.')
tmp <- tempfile('cafe-go-default-'); dir.create(tmp)
tryCatch({
  put <- function(d, name) e$write_tsv_base(d, file.path(tmp, name))
  put(data.frame(FamilyID = events$FamilyID, A = as.integer(events$is_target),
                 B = as.integer(!events$is_target)), 'change.tsv')
  put(data.frame(FamilyID = events$FamilyID, A = .001, B = .001), 'prob.tsv')
  put(data.frame(Orthogroup = events$FamilyID, ref = paste0('g', 1:100)), 'ids.tsv')
  annotation <- rows[, c('go_ids', 'go_aspects', 'go_terms')]
  annotation$gene_id <- paste0('g', match(rows$FamilyID, events$FamilyID))
  put(annotation, 'ref.annotation.tsv')
  run <- function(out, extra = character(), annotation_name = 'ref.annotation.tsv') {
    argv <- c(file.path(root, 'workflow/support/cafe_go_enrichment.r'),
              file.path(tmp, c('change.tsv', 'prob.tsv', 'ids.tsv', annotation_name)),
              file.path(tmp, out), 'A', 'increase', 'BP', extra)
    result <- suppressWarnings(system2(file.path(R.home('bin'), 'Rscript'), shQuote(argv), stdout = TRUE, stderr = TRUE))
    if (!is.null(attr(result, 'status'))) stop(paste(result, collapse = '\n'))
  }
  run('default'); run('explicit', 'event')
  file.copy(file.path(tmp, 'ref.annotation.tsv'), file.path(tmp, 'ref_annotation.tsv'))
  file.copy(file.path(tmp, 'ref.annotation.tsv'), file.path(tmp, 'arbitrary.tsv'))
  run('native_name', annotation_name='ref_annotation.tsv')
  run('explicit_species', c('event', '.05', 'ref'), annotation_name='arbitrary.tsv')
  for (name in list.files(file.path(tmp, 'default'))) {
    stopifnot(identical(readLines(file.path(tmp, 'default', name)), readLines(file.path(tmp, 'explicit', name))))
    stopifnot(identical(readLines(file.path(tmp, 'default', name)), readLines(file.path(tmp, 'native_name', name))),
      identical(readLines(file.path(tmp, 'default', name)), readLines(file.path(tmp, 'explicit_species', name))))
  }
  actual <- e$read_tsv_base(file.path(tmp, 'default', 'enrichment_significant_increase_A_all_go.tsv'))
  stopifnot(nrow(actual) == 2, abs(actual$p_value_adjusted[actual$go_ids == 'GO:T'] - .01644975288516) < 1e-12)
}, finally = unlink(tmp, recursive = TRUE))
cat('CAFE GO default CLI equivalence passed\n')

# A bad new input must not leave old optional GO summaries published.
tmp <- tempfile('cafe-go-failure-'); dir.create(tmp)
tryCatch({
  out <- file.path(tmp, 'out[2]')
  sibling <- file.path(tmp, 'out2')
  dir.create(out); dir.create(sibling)
  target <- 'A[1]<1>'
  summaries <- function(branch) paste0('enrichment_significant_both_', branch,
    c('_all_go.tsv', '_significant_go.tsv'))
  results <- c('family_branch_flags.tsv', 'branch_flags_metadata.tsv', summaries(target))
  stale <- file.path(out, results)
  # Protect the neighbors matched by expanding either or both bracket expressions.
  other_branch <- summaries('A1<1>')
  neighbors <- c(file.path(out, other_branch), file.path(sibling, c(results, other_branch)))
  for (path in stale) writeLines('old success', path)
  for (path in neighbors) writeLines('unrelated result', path)
  dir.create(file.path(out, 'source_evidence'))
  evidence <- file.path(out, 'source_evidence', 'cache.txt')
  writeLines('retained native evidence', evidence)
  argv <- c(file.path(root, 'workflow/support/cafe_go_enrichment.r'),
    rep(file.path(tmp, 'missing.tsv'), 4), out, target, 'both', 'BP', 'cafe_branch_flags')
  result <- suppressWarnings(system2(file.path(R.home('bin'), 'Rscript'), shQuote(argv), stdout=TRUE, stderr=TRUE))
  stopifnot(!is.null(attr(result, 'status')), !any(file.exists(stale)),
    identical(readLines(evidence), 'retained native evidence'))
  for (path in neighbors) stopifnot(identical(readLines(path), 'unrelated result'))
}, finally=unlink(tmp, recursive=TRUE))
cat('CAFE GO failed-input publication regression passed\n')

# Exercise the full CLI when CAFE reports no significant families, and when an
# internal target has both gains and losses.
tmp <- tempfile('cafe-go-boundary-'); dir.create(tmp)
tryCatch({
  put <- function(d, name) e$write_tsv_base(d, file.path(tmp, name))
  native_changes <- changes
  native_changes[['<4>']] <- 0L
  put(native_changes, 'Base_change.tab')
  writeLines(c('#nexus', 'BEGIN TREES;',
    ' TREE family = ((A<1>_9:1,B<2>_3:1)<5>_4:1,C<3>_4:2)<4>_4;', 'END;'), file.path(tmp, 'Base_asr.tre'))
  put(data.frame(Orthogroup=ids,ref=paste0('g',seq_along(ids))), 'ids.tsv')
  put(data.frame(gene_id=paste0('g',seq_along(ids)),go_ids=paste0('GO:',seq_along(ids)),
    go_aspects='BP',go_terms=ids), 'ref.annotation.tsv')
  run <- function(out, target='A<1>', method='cafe_branch_flags') {
    argv <- c(file.path(root,'workflow/support/cafe_go_enrichment.r'),
      file.path(tmp,c('Base_change.tab','Base_branch_probabilities.tab','ids.tsv','ref.annotation.tsv')),
      file.path(tmp,out),target,'both','BP',method,'.05')
    result <- suppressWarnings(system2(file.path(R.home('bin'),'Rscript'),shQuote(argv),stdout=TRUE,stderr=TRUE))
    if (!is.null(attr(result,'status'))) stop(paste(result,collapse='\n'))
    file.path(tmp,out)
  }
  put(prob[0,], 'Base_branch_probabilities.tab')
  put(transform(fam,pvalue=1), 'Base_family_results.txt')
  out <- run('none')
  screened <- e$read_tsv_base(file.path(out,'family_branch_flags.tsv'))
  stopifnot(nrow(screened)==length(ids),!any(screened$selected),!any(screened$branch_reported),
    nrow(e$read_tsv_base(file.path(out,'enrichment_significant_both_A<1>_all_go.tsv')))==0)
  # No selected families still produces the complete fixed background GO set
  # in both directions, rather than disappearing with observed target terms.
  fixed_out <- run('fixed-none', method='cafe_branch_flags_all_go')
  fixed_table <- e$read_tsv_base(file.path(fixed_out,'enrichment_significant_both_A<1>_all_go.tsv'))
  stopifnot(nrow(fixed_table)==2*length(ids), all(fixed_table$p_value_adjusted==1))
  meta <- e$read_tsv_base(file.path(fixed_out,'branch_flags_metadata.tsv'))
  stopifnot(meta$go_scope=='all_annotated_background_go', meta$go_adjustment=='BH_all_requested_directions')
  native_changes[['<5>']][1:2] <- c(3,-3)
  native_changes[['A<1>']][1:2] <- 0L
  put(native_changes,'Base_change.tab')
  native_prob <- prob; native_prob[['<5>']][1:2] <- .001
  # Write native root N/A, not the output-table NA spelling.
  write.table(native_prob,file.path(tmp,'Base_branch_probabilities.tab'),sep='\t',quote=FALSE,row.names=FALSE,na='N/A')
  put(fam,'Base_family_results.txt')
  out <- run('internal','<5>')
  screened <- e$read_tsv_base(file.path(out,'family_branch_flags.tsv'))
  stopifnot(setequal(screened$FamilyID[screened$selected],c('gain','loss')))
  fixed_out <- run('fixed-internal','<5>','cafe_branch_flags_all_go')
  fixed_table <- e$read_tsv_base(file.path(fixed_out,'enrichment_significant_both_<5>_all_go.tsv'))
  stopifnot(nrow(fixed_table)==2*length(ids),
    isTRUE(all.equal(fixed_table$p_value_adjusted,p.adjust(fixed_table$p_value,'BH'))))
},finally=unlink(tmp,recursive=TRUE))
cat('CAFE GO empty-report and internal-target CLI regressions passed\n')

# Reject corrupt event inputs before joining, for both legacy and fixed-GO
# modes. Missing native probability rows remain unreported; they are not imputed.
tmp <- tempfile('cafe-go-event-input-');dir.create(tmp)
tryCatch({
  put <- function(d,name)write.table(d,file.path(tmp,name),sep='\t',quote=FALSE,row.names=FALSE,na='N/A')
  ids <- paste0('F',1:20)
  ch <- data.frame(FamilyID=ids,A=c(rep(-1,10),rep(0,10)),B=c(rep(0,10),rep(-1,10)),Root=0L)
  pr <- data.frame(FamilyID=ids,A=.001,B=.001,Root=NA_real_)
  put(ch,'change.tsv');put(pr,'prob.tsv')
  put(data.frame(Orthogroup=ids,ref=paste0('g',1:20)),'ids.tsv')
  put(data.frame(gene_id=paste0('g',1:20),go_ids=c(rep('GO:0000001',5),rep('GO:0000002',15)),
    go_aspects='BP',go_terms=c(rep('one',5),rep('two',15))),'ann.tsv')
  e$freeze_event_go_universe(file.path(tmp,'change.tsv'),file.path(tmp,'ids.tsv'),file.path(tmp,'ann.tsv'),
    file.path(tmp,'frozen.tsv'),'BP','ref')
  cli <- function(label,method='event',prob=pr,changes=ch,missing_file=FALSE,success=TRUE) {
    put(changes,'change.tsv');put(prob,'prob.tsv')
    inputs <- file.path(tmp,c('change.tsv','prob.tsv','ids.tsv','ann.tsv'))
    if(missing_file)inputs[1]<-file.path(tmp,'missing.tsv')
    argv <- c(file.path(root,'workflow/support/cafe_go_enrichment.r'),inputs,
      file.path(tmp,label),'A','decrease','BP',method,'.05','ref',
      if(method=='event_all_go')file.path(tmp,'frozen.tsv') else character())
    output <- suppressWarnings(system2(file.path(R.home('bin'),'Rscript'),shQuote(argv),stdout=TRUE,stderr=TRUE))
    status <- attr(output,'status');if(is.null(status))status<-0
    if(success && status!=0)stop(paste(output,collapse='\n'))
    stopifnot(if(success)status==0 else status!=0)
    file.path(tmp,label)
  }
  for(method in c('event','event_all_go')) {
    out <- cli(paste0(method,'-valid'),method)
    event_table <- function(p)e$read_tsv_base(file.path(p,'enrichment_significant_decrease_A_all_go.tsv'))
    original <- event_table(out)
    stopifnot(original$n_change_in_target_in_go[original$go_ids=='GO:0000001']==5)
    bad <- pr;bad$B[1]<-NA_real_
    cli(paste0(method,'-missing-cell'),method,bad,success=FALSE)
    cli(paste0(method,'-duplicate-prob'),method,rbind(pr,pr[1,]),success=FALSE)
    bad <- pr;bad$FamilyID[1]<-'unknown'
    cli(paste0(method,'-unknown-prob'),method,bad,success=FALSE)
    for(value in c(-.2,1.2,Inf)) {
      bad <- pr;bad$A[1]<-value
      cli(paste0(method,'-prob-domain-',value),method,bad,success=FALSE)
    }
    cli(paste0(method,'-duplicate-change'),method,changes=rbind(ch,ch[1,]),success=FALSE)
    bad <- ch;bad$A[1]<--1.5
    cli(paste0(method,'-fractional-change'),method,changes=bad,success=FALSE)
    bad <- ch;bad$A[1]<-Inf
    cli(paste0(method,'-nonfinite-change'),method,changes=bad,success=FALSE)
    # A native report can omit families with no significant flags entirely.
    partial <- event_table(cli(paste0(method,'-unreported-row'),method,pr[-1,]))
    stopifnot(partial$n_change_in_target_in_go[partial$go_ids=='GO:0000001']==4)
    # ID-based joins, rather than row positions, preserve counts for reordering.
    shuffled <- event_table(cli(paste0(method,'-reordered'),method,pr[20:1,]))
    fields <- c('go_ids','n_change_in_target_in_go','n_change_out_target_in_go',
      'n_change_in_target_out_go','n_change_out_target_out_go','p_value','p_value_adjusted')
    stopifnot(identical(original[,fields],shuffled[,fields]))
    evidence <- file.path(out,'retained-evidence.txt');writeLines('retained',evidence)
    cli(basename(out),method,missing_file=TRUE,success=FALSE)
    stopifnot(!file.exists(file.path(out,'enrichment_significant_decrease_A_all_go.tsv')),
      !file.exists(file.path(out,'enrichment_significant_decrease_A_significant_go.tsv')),
      identical(readLines(evidence),'retained'),file.exists(file.path(tmp,'frozen.tsv')))
  }
},finally=unlink(tmp,recursive=TRUE))
cat('CAFE event input domains, unreported families, join cardinality and failed-publication regressions passed\n')


# Preserve literal identifiers, while allowing probabilities and counts to keep
# numeric types. Extra fields must never become inferred row names.
tmp <- tempfile('cafe-go-tsv-reader-');dir.create(tmp)
tryCatch({
  path <- file.path(tmp,'input.tsv')
  writeLines(c('FamilyID\tA\tB','001\t1\t0'),path)
  d <- e$read_tsv_base(path)
  stopifnot(identical(d$FamilyID,'001'),is.integer(d$A),is.integer(d$B))
  writeLines(c('#FamilyID\tA\tRoot','001\t0.001\tN/A'),path)
  d <- e$read_tsv_base(path,na='N/A')
  stopifnot(identical(d[['#FamilyID']],'001'),is.numeric(d$A),is.na(d$Root))
  writeLines(c('Orthogroup\tref','001\t0001'),path)
  d <- e$read_tsv_base(path)
  stopifnot(identical(d$Orthogroup,'001'),identical(d$ref,'0001'))
  writeLines(c('gene_id\tvalue','0001\t0.02'),path)
  d <- e$read_tsv_base(path);stopifnot(identical(d$gene_id,'0001'),is.numeric(d$value))
  for(line in c('F1\t1\t0\t9','F1\t1')) {
    writeLines(c('FamilyID\tA\tB',line),path);expect_error(e$read_tsv_base(path))
  }
  writeLines('FamilyID\tA\tRoot',path)
  d <- e$read_tsv_base(path,na='N/A');stopifnot(nrow(d)==0,identical(d$FamilyID,character()))
  # The freeze path and event reader agree on native #FamilyID spelling.
  writeLines(c('#FamilyID\tA','001\t-1'),file.path(tmp,'change.tsv'))
  writeLines(c('Orthogroup\tref','001\t0001'),file.path(tmp,'ids.tsv'))
  writeLines(c('gene_id\tgo_ids\tgo_aspects\tgo_terms','0001\tGO:0000001\tBP\tone'),file.path(tmp,'ann.tsv'))
  frozen <- e$freeze_event_go_universe(file.path(tmp,'change.tsv'),file.path(tmp,'ids.tsv'),file.path(tmp,'ann.tsv'),file.path(tmp,'frozen.tsv'),'BP','ref')
  stopifnot(nrow(frozen)==1,frozen$n_background_families==1)
},finally=unlink(tmp,recursive=TRUE))
cat('CAFE TSV literal identifiers, exact row widths, zero rows and native freeze header regressions passed\n')
