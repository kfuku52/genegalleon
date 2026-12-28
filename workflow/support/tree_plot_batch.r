# Bounded renderer. Results attest rendering only; callers still record and
# verify each family's declared provenance and exact workflow attempt.
argv = commandArgs(trailingOnly=TRUE)
if (length(argv) != 1) stop('Usage: Rscript tree_plot_batch.r PLAN.json')
plan_info = file.info(argv[[1]], extra_cols=FALSE)
if (is.na(plan_info$size) || plan_info$isdir) stop('Plot plan is missing or is a directory: ', argv[[1]])
if (plan_info$size > 1024 * 1024) stop('Plot plan exceeds 1 MiB')
jobs = jsonlite::fromJSON(argv[[1]], simplifyVector=FALSE)
is_json_array = function(x) is.list(x) && is.null(names(x))
if (!is_json_array(jobs) || length(jobs) < 1 || length(jobs) > 32) stop('Expected a JSON array of 1..32 plot jobs')
valid_text = function(x) is.character(x) && length(x) == 1 && !is.na(x) && nzchar(x)
input_paths = function(args) {
  # stat_branch is always one path. Other comma values can be complete
  # filenames too, so split only panel/list values without an exact file.
  values = sub('^[^=]*=', '', args)
  lists = grepl(',', values, fixed=TRUE) & !startsWith(args, '--stat_branch=')
  candidates = lists & startsWith(values, '/')
  if (any(candidates))
    lists[candidates] = !(file.info(values[candidates], extra_cols=FALSE)$isdir %in% FALSE)
  tokens = c(values[!lists], unlist(strsplit(values[lists], ',', fixed=TRUE), use.names=FALSE))
  unique(tokens[startsWith(tokens, '/')])
}
jobs = lapply(jobs, function(job) {
  if (!is.list(job) || !all(c('id','cwd','args','output') %in% names(job)) ||
      !all(vapply(job[c('id','cwd','output')], valid_text, logical(1))) ||
      !is_json_array(job$args) || length(job$args) > 256 ||
      !all(vapply(job$args, valid_text, logical(1))) ||
      (!is.null(job$check_ggimage) && (!is.logical(job$check_ggimage) || length(job$check_ggimage) != 1 || is.na(job$check_ggimage))) ||
      !startsWith(job$cwd, '/') || !dir.exists(job$cwd) || !startsWith(job$output, '/'))
    stop('Invalid plot job. Expected an args array and absolute paths for cwd, output and input files')
  job$args = as.character(job$args)
  job$inputs = input_paths(unique(job$args))
  job
})
if (anyDuplicated(vapply(jobs, function(job) job$id, ''))) stop('Duplicate plot job ID')
batch_path = normalizePath(sub('^--file=', '', grep('^--file=', commandArgs(), value=TRUE)[[1]]))
renderer_path = file.path(dirname(batch_path), 'stat_branch2tree_plot.r')
result_file = paste0(argv[[1]], '.results.json')
if (dir.exists(result_file)) stop('Plot result path is a directory: ', result_file)

# Resolve each distinct parent once, including for as-yet unwritten files.
# Normalize the existing prefix before interpreting .. across a directory link.
directory_key = function(dir) {
  pending = character()
  while (!dir.exists(dir)) {
    pending = c(basename(dir), pending)
    parent = dirname(dir)
    if (parent == dir) stop('Cannot resolve plot directory')
    dir = parent
  }
  key = normalizePath(dir, mustWork=TRUE)
  backtracked = FALSE
  for (part in pending) {
    if (part == '..') {
      key = dirname(key)
      backtracked = TRUE
    } else if (part != '.') {
      key = file.path(sub('/$', '', key), part)
      # After new/.. the next directory may be an existing symlink again.
      if (backtracked) key = normalizePath(key, mustWork=FALSE)
    }
  }
  key
}
path_keys = function(paths) {
  parents = dirname(paths)
  dirs = vapply(unique(parents), directory_key, '')
  keys = file.path(sub('/$', '', dirs[parents]), basename(paths))
  # Only existing file links need a second resolution after their parent.
  links = Sys.readlink(keys)
  linked = !is.na(links) & nzchar(links)
  if (any(linked)) keys[linked] = normalizePath(keys[linked], mustWork=FALSE)
  setNames(keys, paths)
}
destinations = c(vapply(jobs, function(job) job$output, ''), result_file)
protected = c(argv[[1]], batch_path, renderer_path, unlist(lapply(jobs, `[[`, 'inputs'), use.names=FALSE))
keys = path_keys(unique(c(destinations, protected)))
destination_keys = keys[destinations]
is_parent = function(key) any(startsWith(destination_keys, paste0(sub('/$', '', key), '/')))
if (anyDuplicated(destination_keys) || any(destination_keys %in% keys[protected]) ||
    any(vapply(destination_keys, is_parent, logical(1))))
  stop('Conflicting plot batch paths')

renderer_bytes = function() {
  size = file.info(renderer_path)$size
  if (is.na(size) || size > 4 * 1024 * 1024) stop('Invalid renderer source size')
  readBin(renderer_path, 'raw', n=size + 1)
}
source_bytes = renderer_bytes()
expressions = parse(text=rawToChar(source_bytes))
render = function(job) {
  env = NULL
  before_dir = getwd()
  before_packages = grep('^package:', search(), value=TRUE)
  before_options = options()
  before_theme = ggplot2::theme_get()
  had_seed = exists('.Random.seed', envir=globalenv(), inherits=FALSE)
  before_seed = if (had_seed) get('.Random.seed', envir=globalenv()) else NULL
  before_env = Sys.getenv(c('TREEVIS_SPECIES_PARSER','GG_TREE_PLOT_CHECK_GGIMAGE'), unset=NA)
  scratch = tempfile('gg-plot-', tmpdir=job$cwd)
  dir.create(scratch)
  on.exit({
    while (grDevices::dev.cur() > 1) grDevices::dev.off()
    added_options = setdiff(names(options()), names(before_options))
    if (length(added_options)) options(setNames(rep(list(NULL), length(added_options)), added_options))
    options(before_options)
    ggplot2::theme_set(before_theme)
    # Keep namespaces warm, but restore the search path. Package attach hooks
    # (including ggtree's randomized startup citation) then run for each job
    # in the same order as they do for a fresh, seeded Rscript invocation.
    for (package in setdiff(grep('^package:', search(), value=TRUE), before_packages))
      detach(package, character.only=TRUE, unload=FALSE)
    if (had_seed) assign('.Random.seed', before_seed, envir=globalenv()) else if (exists('.Random.seed', envir=globalenv(), inherits=FALSE)) rm('.Random.seed', envir=globalenv())
    for (name in names(before_env)) {
      if (is.na(before_env[[name]])) Sys.unsetenv(name) else do.call(Sys.setenv, setNames(list(before_env[[name]]), name))
    }
    setwd(before_dir)
    unlink(scratch, recursive=TRUE, expand=FALSE)
    env = NULL
    gc(verbose=FALSE)
  })
  result = tryCatch({
    if (!identical(source_bytes, renderer_bytes())) stop('Renderer source changed during batch')
    stat_arg = grep('^--stat_branch=', job$args, value=TRUE)
    if (length(stat_arg) != 1 || !startsWith(sub('^--stat_branch=', '', stat_arg), '/'))
      stop('Batch stat_branch must use one absolute path')
    identities = function() {
      info = file.info(job$inputs, extra_cols=FALSE)
      files = info$isdir %in% FALSE
      list(info=info[files,c('size','mtime','ctime'),drop=FALSE], md5=tools::md5sum(job$inputs[files]))
    }
    before_inputs = identities()
    setwd(scratch)
    if (!is.null(job$species_parser)) Sys.setenv(TREEVIS_SPECIES_PARSER=job$species_parser)
    # The optional dependency decision belongs to this request, never a stale PDF.
    if (!identical(job$check_ggimage, FALSE) && !requireNamespace('ggimage', quietly=TRUE))
      return(list(id=job$id, exit_code=42L, output=job$output))
    Sys.setenv(GG_TREE_PLOT_CHECK_GGIMAGE='0')
    env = new.env(parent=globalenv())
    env$.gg_tree_plot_args = job$args
    eval(expressions, envir=env)
    if (!identical(source_bytes, renderer_bytes())) stop('Renderer source changed before publication')
    if (!identical(before_inputs, identities())) stop('Plot input changed before publication')
    output = file.path(scratch, 'stat_branch2tree_plot.pdf')
    if (!file.exists(output) || file.info(output)$size <= 0) stop('Renderer produced no PDF')
    dir.create(dirname(job$output), recursive=TRUE, showWarnings=FALSE)
    staged = tempfile('.gg-plot-', tmpdir=dirname(job$output))
    on.exit(unlink(staged, expand=FALSE), add=TRUE)
    if (!file.copy(output, staged) || !file.rename(staged, job$output)) stop('PDF publication failed')
    list(id=job$id, exit_code=0L, output=job$output, size_bytes=unname(file.info(job$output)$size))
  }, error=function(e) list(id=job$id, exit_code=1L, output=job$output, detail=conditionMessage(e)))
  result
}
results = lapply(jobs, render)
staged = tempfile('.gg-plot-results-', tmpdir=dirname(result_file))
tryCatch({
  jsonlite::write_json(list(schema='genegalleon-plot-batch-result-v1', completion_evidence=FALSE, results=results),
                       staged, auto_unbox=TRUE)
  if (!file.rename(staged, result_file)) stop('Result publication failed')
}, error=function(e) {
  unlink(staged, expand=FALSE)
  stop(e)
})
if (any(vapply(results, function(result) result$exit_code != 0L, logical(1)))) quit(status=1)
