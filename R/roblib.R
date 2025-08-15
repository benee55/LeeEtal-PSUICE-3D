# Copyright (C) 2009, 2010, 2016, 2017, 2018 Robert W. Fuller
# email: hydrologiccycle@gmail.com
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.
#
# roblib.R


lsj <- function(name=.GlobalEnv)
{
    vars  <- ls(name)
    types <- sapply(sapply(vars, get), typeof)
    types <- types[ types != "closure" ]
    vars  <- names(types)

    return (vars)
}


mpmatch <- function(x, table)
{
    return (which(x == substring(table, 1L, nchar(x))))
}


pindex <- function(x, table, namefn=names)
{
    return (table[ mpmatch(x, namefn(table)) ])
}


named_DEoptim <- function(FUN, lower, upper, control = list(), ...)
{
    FUN2 <- function(p, ...)
    {
        names(p) <- names(lower)
        FUN(p, ...)
    }

    out <- DEoptim(FUN2, lower, upper, control, ...)

    return (out)
}


named_c <- function(..., pos=parent.frame())
{
    varnames <- as.character(match.call(expand.dots=FALSE)$...)
    vec <- c(...)
    names(vec) <- varnames

    return (vec)
}


# AR(n) whitening (approximate; no initial value correction)
arwhiten <- function(res, rhos)
{
    nres  <- length(res)
    nrhos <- length(rhos)
    w <- res[ (nrhos + 1L): nres ]
    for (i in 1:nrhos) {
        w = w - rhos[i] * res [ (nrhos + 1L - i):(nres - i) ]
    }

    return (w)
}


acfwhiten <- function(res, order=2L)
{
    pac <- pacf(res, plot=FALSE)
    return (arwhiten(res, pac$acf[1:order]))
}


sse <- function(observed, model)
{
    sum( (observed - model) ^ 2 )
}


last <- function(x)
{
    return (x[ length(x) ])
}


env <- function(..., hash=T, parent=emptyenv())
{
    as_env(list(...), hash=hash, parent=parent)
}


as_env <- function(srcList, hash=T, parent=emptyenv())
{
    newEnv <- new.env(hash=hash, parent=parent)

    vars <- names(srcList)
    N    <- length(vars)
    for (i in safefor(1:N)) {
        if (!length(vars[i])) {
            stop("variables must be named")
        }
        assign(vars[i], srcList[[ i ]], envir=newEnv)
    }

    return (newEnv)
}


copy_env <- function(srcEnv, hash=T)
{
    newEnv <- new.env(hash=hash, parent=parent.env(srcEnv))

    vars <- ls(srcEnv)
    for (var in vars) {
        assign(var, get(var, envir=srcEnv), newEnv)
    }
    
    return (newEnv)
}


extraParms <- function(fn, ..., hash=T, envir=parent.frame())
{
    newEnv <- as_env(list(...), hash=hash, parent=environment(fn))
    myexpr <- substitute({
        environment(fn) <- newEnv
    })
    eval(myexpr, envir=envir)
}


dllName <- function(basename)
{
    return (paste(basename, .Platform$dynlib.ext, sep=""))
}


dynLoad <- function(basename, ..., srcname=paste(sep="", basename, ".c"), extrasrc=NULL, makevars=NULL)
{
    libName <- dllName(basename)
    error <- F

    # are any of the source files newer than the library?  if so, rebuild
    if (file.exists(libName)) {
        if (any(file.info(c(srcname, extrasrc))$mtime > file.info(libName)$mtime)) {
            error <- T
        }
    }

    # try to load the library;  catch any errors
    if (!error) {
        rc <- tryCatch(dyn.load(libName, ...), error=function(e) { error <<- T; return(e) })
    }

    # rebuild the library if it did not load, or if the source files are out of date
    if (error) {
        #
        # support building source files that R does not recognize, such as *.F, by changing
        # extension from *.F to *.o; add suffix in R_MAKEVARS_USER
        #
        objname <- sub('\\.[^ \\.]+$', '\\.o', srcname)
        cmd     <- paste(makevars, "R CMD SHLIB --preclean -o", libName, paste(objname, collapse=" "))
        rc      <- system(cmd, intern=F)
        if (rc != 0) {
            stop(paste("could not build library", libName))
        }
        rc <- dyn.load(libName, ...)
    }

    return (rc)
}


dynUnload <- function(basename)
{
    tryCatch(dyn.unload(dllName(basename)), error=identity)
}


dynReload <- function(basename, ...)
{
    dynUnload(basename)
    dynLoad(basename, ...)
}


loadSlrModel <- function()
{
    dynReload("slrmodel", srcname=c("slrmodel.c", "r.c"), extrasrc="r.h")
}


safefor <- function(seq)
{
    if (last(seq) < seq[1L]) {
        seq <- integer(0)
    }

    return (seq)
}


prmatrix <- function(nbatch, xvals)
{
    prchain <- matrix(nrow=nbatch, ncol=length(xvals))
    colnames(prchain) <- as.character(xvals)

    return (prchain)
}


matrixAddRows <- function(m, n) rbind(m, matrix(nrow=n, ncol=ncol(m)))


# global data pollutes lsj()
gtzero <- function()
{
    # gtzero is used where the constraint is > 0
    return (1e-16)
}


iszero <- function(x)
{
    return (x >= 0 & x <= gtzero())
}


rmif <- function(..., list=character(), envir=parent.frame(), inherits=FALSE)
{
    varnames <- as.character(match.call(expand.dots=FALSE)$...)
    for (name in c(list, varnames)) {
        if (exists( name, envir=envir, inherits=inherits)) {
            rm(list=name, envir=envir, inherits=inherits)
        }
    }
}


burnlen <- function(chain)
{
    return (min(250000L, as.integer(nrow(chain) / 4)))
}


burnedInd <- function(chain)
{
    start <- burnlen(chain) + 1L

    return (start:nrow(chain))
}


burninInd <- function(chain)
{
    return (1:burnlen(chain))
}


rowXxx <- function(x, f, ...)
{
    rows <- nrow(x)
    vals <- numeric(length=rows)
    names(vals) <- rownames(x)
    for (row in safefor(1:rows)) {
        vals[row] <- f(x[row, ], ...)
    }

    return (vals)
}


colXxx <- function(x, f, ...)
{
    cols <- ncol(x)
    vals <- numeric(length=cols)
    names(vals) <- colnames(x)
    for (col in safefor(1:cols)) {
        vals[col] <- f(x[, col], ...)
    }

    return (vals)
}


#rowMean <- function(x, ...) { rowXxx(x, mean, ...) }
#colMean <- function(x, ...) { colXxx(x, mean, ...) }


colMode <- function(x, ...) { colXxx(x, fMode, ...) }

fMode <- function(col, ...)
{
    dens <- density(col, ...)
    ind  <- which.max(dens$y)
    return (dens$x[ind])
}


assert <- function(assertion, text="expression is FALSE")
{
    if (!assertion) {
        #text <- deparse(substitute(assertion))
        stop(text)
    }
}


rename <- function(oldname, newname, envir=parent.frame(), inherits=FALSE)
{
    old <- get(oldname,  envir=envir, inherits=inherits)
    assign(newname, old, envir=envir, inherits=inherits)
    rm(list=oldname,     envir=envir, inherits=inherits)
}


loadChains <- function(filenames, oldnames=c("daisctx", "prdaisctx"), newnames=c("as", "pr"),
                       envir=.GlobalEnv)
{
    for (i in 1:length(filenames)) {
        load(filenames[i], envir=envir)
        for (j in safefor(1:length(oldnames))) {
            rename(oldnames[j], paste(newnames[j], i, sep=""), envir=envir)
        }
    }
}


# chainload("../runs/paper/ar1/prperf", oldnames=c("grinassimctx", "prgrinctx"), newnames=c("gr", "pr"))
chainload <- function(basename, oldnames=NULL, newnames=NULL, envir=.GlobalEnv)
{
    n <- 1L
    while(T) {

        filename <- paste(basename, n, sep="")
        if (!file.exists(filename)) {
            break
        }
        load(filename, envir=envir)
        for (i in safefor(1:length(oldnames))) {
            rename(oldnames[i], paste(newnames[i], n, sep=""), envir=envir)
        }

        n <- n + 1L
    }
}


thinChain <- function(chain, nthin=10000L)
{
    rows <- nrow(chain)

    # would random be better?  probably not:  predictions are already
    # randomly drawn from the assimilation chain;  the assimilation chain
    # should be sampled uniformly to avoid missing excursions
    # in parameter space
    #
    chain <- chain[ seq(1L, rows, len=min(nthin, rows)), ]

    return (chain)
}


sampleChain <- function(chain, nbatch, replace=T)
{
    return (chain[ sample(nrow(chain), nbatch, replace=replace), ])
}


acceptRate <- function(chain)
{
    rows <- nrow(chain)
    dups <- length(which(duplicated.rows(chain)))
    return ((rows - dups) / rows)
}


notDir <- function(filenames)
{
    fileinfo  <- file.info(filenames)
    filenames <- rownames(fileinfo[fileinfo[, "isdir"] == F, ])

    return (filenames)
}


gmslLab <- function(year=NULL)
{
    if (is.null(year)) {
        return ("Global mean sea-level anomaly (m)")
    } else {
        return (paste("Global mean sea-level anomaly in year", year, "(m)"))
    }
}


slrGreenlandLab <- function()
{
    return ("Sea-level rise from Greenland ice (m)")
}


# DEPRECATED:  this is re-defined below
# this depends on formLibPath() and/or .robPath existing in .Rprofile;
loadLibrary <- function(package)
{
    if (FALSE == file.exists(.robPath)) {
        fqp <- formLibPath(getwd())
        print(paste("updating library path from", .robPath, "to", fqp))
        .robPath <<- fqp
    }
    path <- paste(.robPath, "/", package, sep="")
    if (length(notDir(path))) {

        # need to build the package
        install.packages(package, lib=.robPath, dependencies=TRUE, repos=paste("file:", getwd(), sep=""), type="source")
    }

    return (require(package, character.only=T))
}


loadLibrary <- function(package)
{
    library(package, character.only=T)
}


configFixedParms <- function(assimctx, fp)
{
    if (!is.null(fp)) {
        ind <- which(names(assimctx$lbound) %in% names(fp))
        if (length(ind)) {
            assimctx$lbound <- assimctx$lbound[ -ind ]
            assimctx$ubound <- assimctx$ubound[ -ind ]
            assimctx$units  <- assimctx$units [ -ind ]
        }

        # allow overriding things like max_sle
        #assimctx$ep <- append(assimctx$ep, fp)
        assimctx$ep <- replace(assimctx$ep, names(fp), fp)
    }
}


bool <- function(b)
{
    return (substring(as.character(b), 1L, 1L))
}


prThinChains <- function(
    prctx=prallgrgisctx,
    names=c("prchain", "otherchain", "gischain", "ds_gis", "seq_gischain", "seq_otherchain", "ds_total"),
    nthin=10000L
    )
{
    for (name in names) {
        chain <- get(name, envir=prctx)
        chain <- thinChain(chain, nthin)
        assign(name, chain, envir=prctx)
    }
}


prTrimChain <- function(prchain=prdaisctx$prchain, lower, upper)
{
    xvals <- as.numeric(colnames(prchain))

    if (missing(lower)) {
        lower <- xvals[1L]
    }
    if (missing(upper)) {
        upper <- last(xvals)
    }

    indices <- which( (xvals >= lower) & (xvals <= upper) )
    xvals   <- xvals[indices]
    prchain <- prchain[ , indices]

    colnames(prchain) <- as.character(xvals)

    return (prchain)
}


prTrimChains <- function(prctx=prdaisctx, names="prchain", lower, upper)
{
    for (name in names) {
        chain <- get(name,  envir=prctx)
        chain <- prTrimChain(chain, lower, upper)
        assign(name, chain, envir=prctx)
    }
}


capitalize <- function(s) {
    paste(toupper(substring(s, 1L, 1L)), substring(s, 2L), sep="")
}


# TODO:  separate some parts of roblib.R into stats.R and chains.R?
rejectSample <- function(x, tgt_dist)
{
    # need to cut the artifacts at the edges.  less bandwidth does it.
    # need a bigger gridsize for less smoothing.  canonical did not help.
    #
    kernel <- "box"
    bw     <- 0.25 * dpik(x, kernel=kernel)
    d      <- bkde(x, kernel=kernel, bandwidth=bw, gridsize=2003L)
    d_fn   <- approxfun(d)

    # instrumental density
    h_x   <- d_fn(x)

    # target density
    f_x   <- density(tgt_dist, x, log=F)

    # make sure h(x) envelopes f(x)
    c     <- max(f_x) / min(h_x)

    # uniform random draw
    u     <- runif(length(x), 0, 1)

    # rejection sample formula
    index <- (u < f_x / (h_x * c))

    return (index)
}


condMeans <- function(x, y, xlim=range(x), nbins=401L, na.rm=T)
{
    nBreaks  <- nbins + 1L  # +1 for the end points
    breaks_x <- seq(xlim[1L], xlim[2L], length.out=nBreaks)
    midpts_x <- (breaks_x[ 1:(nBreaks - 1L) ] + breaks_x[ 2:nBreaks ]) / 2
    binned_x <- .bincode(x, breaks_x, include.lowest=T)
    counts_y <- tabulate(binned_x, nbins)

    sums_y <- numeric(length=nbins)
    for (bin in 1:nbins) {
        sums_y[ bin ] <- sum( y[ which(binned_x == bin) ] )
    }

    means_y <- sums_y / counts_y

    if (na.rm) {
        finite   <- which(is.finite(means_y))
        midpts_x <- midpts_x[ finite ]
        means_y  <- means_y [ finite ]
    }

    return (list(x=midpts_x, y=means_y))
}


constrain <- function(x, xlim)
{
    lo <- which(x < xlim[1L])
    x[ lo ] <- xlim[1L]
    hi <- which(x > xlim[2L])
    x[ hi ] <- xlim[2L]

    return (x)
}


loadGlobal <- function(file, envir=.GlobalEnv, verbose=F)
{
    return (load(file=file, envir=envir, verbose=verbose))
}


KLdiverge <- function(y1, y2, r=range(y1, y2), nbins=1009L)
{
    if (length(y1) > length(y2)) {
        y1 <- sample(y1, size=length(y2))
    } else if (length(y1) < length(y2)) {
        y2 <- sample(y2, size=length(y1))
    }
    bin1 <- discretize(y1, nbins, r)
    bin2 <- discretize(y2, nbins, r)
   #KL.empirical(bin1, bin2, unit="log2")                          # maximum likelihood
   #KL.Dirichlet(bin1, bin2, a1=0, a2=0, unit="log2")              # maximum likelihood
    KL.Dirichlet(bin1, bin2, a1=1/nbins, a2=1/nbins, unit="log2")  # Schurmann-Grassberger (1996)
}


colQuantile <- function(x, probs=c(0.025, 0.975), ...)
{
    q <- t(apply(x, MARGIN=2, FUN=function(col, ...) { quantile(col, probs=probs, ...) }, ...))
    colnames(q) <- probs

    return (q)
}


ciCalc <- function(..., xvals=colnames(chains[[1L]]), probs=c(0.025, 0.975), chains=list(...))
{
    cictx <- env()

    cols <- which(colnames(chains[[1L]]) %in% xvals)
    cictx$cols  <- cols
    cictx$xvals <- xvals

    cictx$means <- list()
    cictx$cis   <- list()
    cictx$range <- numeric()

    for (i in 1:length(chains)) {
        if (1L == length(cols)) {
            cictx$means[[i]] <- mean(chains[[i]][, cols])
            cictx$cis[[i]]   <- quantile(chains[[i]][, cols], probs=probs)
        } else {
            cictx$means[[i]] <- colMeans(chains[[i]][, cols])
            cictx$cis[[i]]   <- colQuantile(chains[[i]][, cols], probs=probs)
        }
        cictx$range <- range(cictx$range, cictx$cis[[i]])
    }

    return (cictx)
}


duplicated.rows <- function(x, ...) UseMethod("duplicated.rows")

duplicated.rows.matrix <- function(x, ...)
{
    # u is the row before v. initial value is irrelevant; first result is ignored.
    u <- numeric(length=ncol(x))
    compare <- function(v)
    {
        dup  <- isTRUE(all.equal(u, v, check.attributes=F))
        u   <<- v
        return (dup)
    }

    dup <- apply(x, MARGIN=1L, FUN=compare)
    if (length(dup)) { dup[1L] <- F }
    return (dup)
}

duplicated.rows.rleMatrix <- function(x, ...)
{
    dup         <- rep(T, length.out=length(x$ind))
    notdup      <- diffinv(head(x$lengths, -1L), xi=1)
    dup[notdup] <- F
    return (dup)
}

rleMatrix <- function(m)
{
    if (class(m) == "rleMatrix") { return (m) }
    orig_i <- which(!duplicated.rows(m))
    rl     <- diff(c(orig_i, nrow(m) + 1L))
    full_i <- rep(1:length(rl), rl)
    vals   <- m[orig_i, , drop=F ]

    #sum(rl)
    #all(vals[full_i, ] == m)

    return (structure(list(lengths=rl, values=vals, ind=full_i), class="rleMatrix"))
}

`[.rleMatrix` <- function(x, i, j, drop=T)
{
    if (2L == nargs() - !missing(drop)) {
        return (x$values[ x$ind, ][ i ])
    }
    return (x$values[ x$ind[ i ], j, drop=drop ])
}

`[[.rleMatrix` <- function(x, i, j, exact=T)
{
    if (2L == nargs() - !missing(exact)) {
        return (x$values[ x$ind, ][[ i, exact=exact ]])
    }
    return (x$values[[ x$ind[ i ], j, exact=exact ]])
}

dim.rleMatrix        <- function(x) { return (c(length(x$ind),  ncol(x$values))) }
#length.rleMatrix    <- function(x) { return (  length(x$ind) * ncol(x$values)) }
length.rleMatrix     <- function(x) { return (prod(dim(x))) }
dimnames.rleMatrix   <- function(x) { return (dimnames(x$values)) }


# need library(parallel) to call this function
exec <- function(expr, local=F)
{
    if (local) {
        return (expr)
    }

    proc   <- mcparallel(expr)
    output <- mccollect(proc)
    return (output[[1]])
}


runExternal <- function(fun, sources=NULL, ...)
{
    runenv <- env()

    runenv$sources <- sources
    runenv$call    <- as.call(list(fun, ...))

    saveFile <- tempfile(tmpdir='.')
    save(list=ls(all.names=TRUE, envir=runenv), file=saveFile, compression_level=1, envir=runenv)
    system(paste("Rscript runner.R", saveFile))
    load(saveFile, envir=runenv)
    file.remove(saveFile)

    return (runenv$result)
}
