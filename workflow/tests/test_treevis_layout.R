suppressPackageStartupMessages(library(genegalleon.treevis))
suppressPackageStartupMessages(library(ggplot2))
output = Sys.getenv('TREEVIS_LAYOUT_OUTPUT', unset=tempfile('treevis-layout-'))
dir.create(output, showWarnings=FALSE, recursive=TRUE)
pdf(file.path(output, 'measure.pdf'))
base = ggplot(data.frame(x=1:3,y=1:3),aes(x,y)) + geom_point() + theme_classic()
g = list(tree=base, domain=base)
a = treevis_layout_mm(g)
b = treevis_layout_mm(c(g,list(extra=base)))
stopifnot(identical(a$widths_mm,b$widths_mm[names(g)]),
          b$width_mm > a$width_mm,
          a$panel_widths_mm['tree'] >= 60,
          a$panel_widths_mm['domain'] == 22.5)
# Overrides may increase minima, but may never squeeze a column.
c = treevis_layout_mm(g, 'tree:1,domain:90')
stopifnot(c$panel_widths_mm['tree'] == a$panel_widths_mm['tree'],
          c$panel_widths_mm['domain'] >= 90)
for (bad in c('tree:0','tree:-1','tree:NaN','tree:Inf','tree','tree:1:2')) {
    stopifnot(inherits(try(treevis_layout_mm(g,bad),silent=TRUE),'try-error'))
}
text_plot = function(label, size=3) ggplot(data.frame(x=0,y=1,label=label),aes(x,y,label=label)) +
    geom_text(size=size,hjust=0) + scale_x_continuous(limits=c(0,1),expand=expansion(mult=0)) + theme_void()
w = function(p) treevis_layout_mm(list(tiplabel=p))$panel_widths_mm[[1]]
stopifnot(w(text_plot('WWWW')) > w(text_plot('iiii')),
          w(text_plot('label',6)) > w(text_plot('label',3)))
heat = function(n) ggplot(expand.grid(group=letters[seq_len(n)],y=1:3),aes(group,y)) + geom_tile() + theme_void()
stopifnot(treevis_layout_mm(list(heatmap=heat(10)))$panel_widths_mm >= 40,
          treevis_layout_mm(list(heatmap=heat(10)))$width_mm > treevis_layout_mm(list(heatmap=heat(2)))$width_mm)
# Check actual fixed panel units and the physical PDF page size.
for (name in names(a$plots)) {
    gt = a$plots[[name]]
    panel = gt$layout[gt$layout$name == 'panel',]
    actual = grid::convertWidth(sum(gt$widths[panel$l:panel$r]),'mm',valueOnly=TRUE)
    stopifnot(abs(actual-a$panel_widths_mm[name]) < 1e-8)
}
dev.off()
plot = cowplot::plot_grid(plotlist=a$plots,nrow=1,align='h',axis='bt',rel_widths=a$widths_mm)
file = file.path(output,'layout.pdf')
ggsave(file,plot,width=a$width_mm,height=80,units='mm',limitsize=FALSE)
read_width = "import re,sys; data=open(sys.argv[1],'rb').read(); m=re.search(rb'/MediaBox\\s*\\[\\s*0\\s+0\\s+([0-9.]+)',data); print(float(m.group(1)))"
points = as.numeric(system2('python', c('-c',shQuote(read_width),shQuote(file)),stdout=TRUE))
# R's PDF MediaBox rounds to whole points.
stopifnot(abs(points * 25.4/72 - a$width_mm) < 25.4/72)
cat('Physical layout tests passed. Output:',file,'\n')

# Display text does not change the IDs used to align annotation panels.
taxon <- 'Pityrogramma_trifoliata'
scaffold <- 'scaffold-UJTT-2002501'
long <- paste0(taxon, '_', taxon, '_', scaffold, '-', taxon, '-A')
ids <- c(long, 'REF_MF417642.1', 'Alsophila_spinulosa_Alsophila_spinulosa_Aspi01Gene06912',
         'Arabidopsis_thaliana_AT1G08465.1')
tips <- list(tree=list(data=data.frame(isTip=TRUE, label=ids, y=seq_along(ids), tiplab_color='black')))
opts <- list(font_size=6, font_size_factor=0.352777778, margins=rep(0,4))
aliases <- tempfile(fileext='.tsv')
writeLines(c('tip_id\tdisplay_label', 'REF_MF417642.1\tAnthoceros agrestis MTPSL3 (MF417642.1)'), aliases)
pdf(NULL)
annotated <- add_tiplabel_column(tips, c(opts, list(tip_label_table=aliases)))[['tiplabel']]
expected <- c(paste0(taxon, '_', scaffold, '-A'), 'Anthoceros agrestis MTPSL3 (MF417642.1)',
              'Alsophila_spinulosa_Aspi01Gene06912', ids[4L])
stopifnot(identical(as.character(annotated$data$label), ids),
          identical(ggplot_build(annotated)$data[[1]]$label, expected))
writeLines(c('tip_id\tdisplay_label', paste(long, ids[4L], sep='\t')), aliases)
collision <- add_tiplabel_column(tips, c(opts, list(tip_label_table=aliases)))[['tiplabel']]
stopifnot(identical(collision$data$display_label[c(1L,4L)], ids[c(1L,4L)]))
writeLines(c('tip_id\tdisplay_label', 'missing\tUnknown'), aliases)
stopifnot(inherits(try(add_tiplabel_column(tips, c(opts, list(tip_label_table=aliases))),
                      silent=TRUE), 'try-error'))
dev.off()
unlink(aliases)

# Compact annotation columns and independent legend filtering.
pdf(NULL)
keys <- sprintf('motif%02d', 1:30)
annotation <- ggplot(data.frame(x=seq_along(keys), y=1, key=factor(keys, levels=keys)),
    aes(x,y,fill=key)) + geom_tile() +
    scale_fill_manual(values=setNames(grDevices::rainbow(length(keys)),keys)) +
    theme_minimal(base_size=6) + theme(legend.position='bottom')
attr(annotation, 'treevis_legend_counts') <- setNames(30:1, keys)
fit_legend <- getFromNamespace('treevis_fit_fill_legend', 'genegalleon.treevis')
fitted <- fit_legend(annotation,20.5,'test')$plot
visible <- attr(fitted,'treevis_legend_visible')
stopifnot(length(visible)>0, length(visible)<length(keys),
          identical(visible, keys[seq_along(visible)]),
          identical(ggplot_build(annotation)$data[[1]]$fill,
                    ggplot_build(fitted)$data[[1]]$fill),
          nrow(ggplot_build(annotation)$data[[1]]) == nrow(ggplot_build(fitted)$data[[1]]),
          grid::convertWidth(grid::grobWidth(cowplot::get_legend(fitted)), 'mm', valueOnly=TRUE) <= 20.5)
compact <- treevis_layout_mm(list(domain=annotation, fimo=annotation, alignment=base, synteny=base))
stopifnot(all(compact$panel_widths_mm == 22.5))
wider <- treevis_layout_mm(list(domain=annotation, fimo=annotation), 'domain:50')
stopifnot(all(wider$panel_widths_mm == 50),
          length(wider$legend_entries$fimo) >= length(compact$legend_entries$fimo))
# A query tile's 0.9 x 0.9 geometry must remain square in physical units.
input <- list(tree=list(data=data.frame(isTip=TRUE,label=paste0('g',1:10),y=1:10,
                                       query_marker=rep(c('Best hit','-'),5))))
q <- add_categorical_column(input, list(font_size=6,margins=rep(0,4)),
    'categorical,query_marker,Query','query_marker','Query')
q$tree <- NULL
ql <- treevis_layout_mm(q, height_mm=100)
gt <- ql$plots[[1]]
cell <- gt$layout[gt$layout$name == 'panel',]
outside <- setdiff(seq_along(gt$heights),seq.int(cell$t,cell$b))
y_mm <- 100 - sum(grid::convertHeight(gt$heights[outside],'mm',valueOnly=TRUE))
ranges <- ggplot_build(q[[1]])$layout$panel_params[[1]]
stopifnot(abs(ql$panel_widths_mm[[1]]*0.9/diff(ranges$x.range) - y_mm*0.9/diff(ranges$y.range)) < 1e-8)
dev.off()
cat('Compact panels, query squares, and frequency-limited legends passed.\n')

# Expression cells remain square across tip and sample counts, including a
# width override that requires the output page to grow taller.
pdf(NULL)
expression_layout <- function(n_tip, n_sample, override=NULL) {
    labels <- paste0('gene',seq_len(n_tip))
    input <- list(tree=list(data=data.frame(isTip=TRUE,label=labels,y=seq_len(n_tip),
                                            tiplab_color='black')))
    values <- as.data.frame(matrix(1, nrow=n_tip, ncol=n_sample))
    names(values) <- paste0('sample',seq_len(n_sample))
    row.names(values) <- labels
    panel <- add_heatmap_column(input, list(font_size=6,margins=rep(0,4)), values,
                                gname='heatmap,expression_')[['heatmap,expression_']]
    layout <- treevis_layout_mm(list('heatmap,expression_'=panel),
                                panel_widths_mm=override,
                                height_mm=max(3,n_tip/10)*25.4)
    gt <- layout$plots[[1]]
    cell <- gt$layout[gt$layout$name == 'panel',]
    outside <- setdiff(seq_along(gt$heights),seq.int(cell$t,cell$b))
    panel_height <- layout$height_mm - sum(grid::convertHeight(
        gt$heights[outside],'mm',valueOnly=TRUE))
    built <- ggplot_build(panel)
    tile <- built$data[[1]][1,]
    ranges <- built$layout$panel_params[[1]]
    tile_width <- layout$panel_widths_mm[[1]] * (tile$xmax-tile$xmin) /
        diff(ranges$x.range)
    tile_height <- panel_height * (tile$ymax-tile$ymin) / diff(ranges$y.range)
    stopifnot(abs(tile_width-tile_height) < 1e-7)
    layout
}
for (n_tip in c(10, 30)) {
    widths <- vapply(c(1, 3, 10), function(n) expression_layout(n_tip,n)$panel_widths_mm[[1]], numeric(1))
    stopifnot(all(diff(widths) > 0))
}
compact <- expression_layout(60, 3)
stopifnot(compact$widths_mm[[1]] < 20)
expression_ticks <- function(max_value) {
    labels <- c('gene1', 'gene2')
    input <- list(tree=list(data=data.frame(isTip=TRUE,label=labels,y=1:2,
                                            tiplab_color='black')))
    values <- data.frame(sample1=c(0,max_value),row.names=labels)
    panel <- add_heatmap_column(input,list(font_size=6,margins=rep(0,4)),values,
                                gname='heatmap,expression_')[['heatmap,expression_']]
    scale <- panel$scales$get_scales('fill')
    stopifnot(identical(scale$limits,c(0,max_value)),
              identical(panel$theme$legend.ticks$colour,'black'),
              identical(panel$theme$legend.ticks$linewidth,0.3))
    scale$breaks
}
stopifnot(identical(expression_ticks(868.842),c(0,400,800)),
          isTRUE(all.equal(expression_ticks(0.87),c(0,0.4,0.8))))
default <- expression_layout(20, 3)
wider <- expression_layout(20, 3, 'heatmap:20')
stopifnot(wider$panel_widths_mm[[1]] >= 20,
          wider$height_mm > default$height_mm)
dev.off()
cat('Square expression heatmaps and sample-dependent widths passed.\n')
