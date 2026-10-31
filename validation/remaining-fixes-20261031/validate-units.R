output <- 'validation/remaining-fixes-20261031'
options(warn = 2)
pkgload::load_all('PastMoments', quiet=TRUE)
cases <- readRDS('validation/disparity-normalization-20261031/article-inputs.rds')
results <- list()
for (name in names(cases)) {
    case <- cases[[name]]
    maximum <- max(compute_node_depths(case$tree))
    times <- seq(maximum/2000,maximum,length.out=2000)[
        round(seq(1,2000,length.out=6))
    ]
    for (method in c('qapprox','davies','liu')) {
        args <- list(tree=case$tree,trait=case$trait,clades=case$clades,
            times=times,variance_probs=c(.25,.5,.75),quantile_method=method,
            check_psd=TRUE)
        reference <- do.call(reconstruct_empirical_moments,args)
        for (units in c('trait','time')) {
            scale <- if (units=='trait') 1e-7 else 1e-13
            scaled <- args
            if (units=='trait') {
                scaled$trait <- case$trait*scale
            } else {
                scaled$tree$edge.length <- case$tree$edge.length*scale
                scaled$times <- times*scale
            }
            actual <- do.call(reconstruct_empirical_moments,scaled)
            b <- actual$data; a <- reference$data
            stopifnot(identical(a[c('clade','quantity','n_lineages')],
                                b[c('clade','quantity','n_lineages')]))
            if (units=='trait') {
                means <- b$quantity=='empirical_mean'
                for (column in c('expectation','q25','q50','q75')) {
                    b[[column]][means] <- b[[column]][means]/scale
                    b[[column]][!means] <- b[[column]][!means]/scale^2
                }
                b$variance[means] <- b$variance[means]/scale^2
                b$variance[!means] <- b$variance[!means]/scale^4
                b$expected_variance <- b$expected_variance/scale^2
                b$expected_sd <- b$expected_sd/scale
            }
            columns <- setdiff(names(a),c('time','clade','quantity','n_lineages'))
            column_errors <- vapply(columns,function(col) {
                x <- a[[col]]; y <- b[[col]]
                stopifnot(identical(is.finite(x),is.finite(y)))
                valid <- is.finite(x)
                if (!any(valid)) return(0)
                max(abs(x[valid]-y[valid])/pmax(1,abs(x[valid])))
            },numeric(1))
            error <- max(column_errors)
            results[[length(results)+1L]] <- data.frame(
                dataset=name,method=method,units=units,scale=scale,
                max_scaled_error=error)
            if (error >= 2e-5) {
                print(results[[length(results)]])
                print(column_errors)
                saveRDS(list(reference=reference,actual=actual,rescaled=b),
                        file.path(output,'unit-failure.rds'))
            }
            stopifnot(error<2e-5)
        }
        cat(name,method,'passed\n'); flush.console()
    }
}
write.csv(do.call(rbind,results),file.path(output,'unit-invariance.csv'),row.names=FALSE)
print(do.call(rbind,results))
