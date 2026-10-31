# Compare plot metadata with the exact plot calls from scriptFigures.R.
# Both renderers receive the same corrected data, isolating graphical changes.
output <- 'validation/remaining-fixes-20261031'
archive <- paste0('validation/disparity-normalization-20261031/',
                  'PastMoments_0.1-before-normalization.tar.gz')
baseline <- tempfile('PastMoments-figure-baseline-')
dir.create(baseline)
utils::untar(archive,exdir=baseline)
load_engine <- function(path) {
    e <- new.env(parent=globalenv())
    for (f in list.files(path,pattern='[.]R$',full.names=TRUE)) sys.source(f,e)
    e
}
old <- load_engine(file.path(baseline,'PastMoments/R'))
current <- load_engine('PastMoments/R')
data <- new.env(parent=globalenv())
data$result_all <- readRDS(file.path(output,'cetacea_all-current.rds'))
data$result_clades <- readRDS(file.path(output,'cetacea_clades-current.rds'))
data$colors <- current$make_clade_colors(names(data$result_clades$clades))
data$result_comparison <- data$result_clades
all_rows <- data$result_all$data[
    data$result_all$data$quantity=='empirical_variance',,drop=FALSE]
data$result_comparison$data <- rbind(data$result_clades$data,all_rows)
data$result_comparison$clades <- c(list(all=data$result_all$tree$tip.label),
                                  data$result_clades$clades)
data$colors_comparison <- c(all='black',data$colors)
figures <- list()
figure <- NULL
width <- height <- NULL
for (expr in parse('scriptFigures.R')) {
    if (!is.call(expr) || !is.symbol(expr[[1L]])) next
    if (identical(expr[[1L]],as.name('pdf'))) {
        figure <- expr$file
        width <- expr$width; height <- expr$height
    }
    if (!identical(expr[[1L]],as.name('plot')) ||
        is.null(figure) || !figure %in% paste0('Figure',2:7,'.pdf')) next
    if (figure=='Figure6.pdf') {
        data$result_all <- readRDS(file.path(output,'mammals_all-current.rds'))
    }
    args <- lapply(as.list(expr)[-1L],eval,envir=data)
    infos <- list()
    for (version in c('old','current')) {
        grDevices::pdf(tempfile(fileext='.pdf'),width=width,height=height)
        infos[[version]] <- do.call(get(version)$plot.empirical_moment_reconstruction,args)
        grDevices::dev.off()
    }
    same <- identical(infos$old,infos$current)
    figures[[length(figures)+1L]] <- data.frame(figure=figure,metadata_identical=same)
    stopifnot(same)
}
figures <- do.call(rbind,figures)
write.csv(figures,file.path(output,'figure-settings.csv'),row.names=FALSE)
print(figures)
