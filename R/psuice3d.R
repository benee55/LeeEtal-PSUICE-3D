# Copyright (C) 2018, 2019 Robert W. Fuller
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
# psuice3d.R

source('roblib.R')

library(parallel)  # need for exec() function in roblib.R


loadIceModels <- function(libs=c("lig", "lgmfut", "plio"), resol=c(80, 40, 20), timestep=c(8, 0, 0))
{
    hdrname <- list.files("../fortran", pattern=".+\\.h$", full.names=T)
    srcname <- list.files("../fortran", pattern=".+\\.F$", full.names=T)

    for (lib in libs) {
        for (i in 1:length(resol)) {
            res <- resol[i]
            ts  <- timestep[i]
            makefile <- paste("Makevars_", lib, sep="")
            makevars <- paste('R_MAKEVARS_USER="', makefile, '" RESOL=', res, sep="")
            if (ts) {
                makevars <- paste(makevars, ' TIMESTEP=', ts, sep="")
            }
            dynReload(
                paste(lib, res, sep=""),
                srcname=srcname,
                extrasrc=c(hdrname, makefile, "Makevars_common"),
                makevars=makevars
                )
        }
    }
}


runIceModelSub <- function(
    param = c(
        OCFACMULT =     1.0,    # [1.e-.5, 1.e0, 1.e.5]
        OCFACMULTASE =  1.0,    # [1.e0, 1.e.5, 1.e1]
        CALVNICK =      1.0,    # [0, 1, 2]
        CRHSHELF =      1.0e-5, # [1.e-7, 1.e-5.5, 1.e-4]
        TAUASTH =    3000.0,    # [1000, 3000, 5000]
        CALVLIQ =     100.0,    # [0, 100, 200]
        CLIFFVMAX =    12.0e3,  # [0, 6000, 12000]
        FACEMELTRATE = 10.0,    # [0, 10, 20]
        ENHANCESHEET =  1.0,    # [1.e-1, 1.e0, 1.e1]
        ENHANCESHELF =  0.3,    # [.3e-1, .3e0, .3e1]
        crhfac =        1.0     # [1.e-2, 1.e0, 1.e2]
        ),
    runDir='../run',
    PACKAGE='plio',
    resol=80,
    local=F
    )
{
    nx <- ny <- 160 / resol * 35
    plio <- lig <- lgm <- mod <- obs <- fut_2100 <- fut_2200 <- fut_2300 <- fut_2400 <- fut_2500 <- double(3)
    mod_h <- mod_mask <- obs_h <- obs_mask <- matrix(double(1), nrow=nx, ncol=ny)
    mod_rms <- -2.0

    output <- NULL

    realPackage <- paste(PACKAGE, resol, sep="")
    dyn.load(dllName(realPackage))
    #loadIceModels(libs=PACKAGE)
    oldwd  <- getwd()
    tryCatch(
    {
        dir.create(runDir, showWarnings=F, recursive=T)
        setwd(runDir)
        if (file.exists("crhmelfilein"))  file.remove("crhmelfilein", "restartin")
        file.symlink("../data/crhmelfile_inv80", "crhmelfilein")
        if (PACKAGE == 'lgmfut')  file.symlink("../data/restart_glac80_30000", "restartin")
        else                      file.symlink("../data/restart_ctl80",        "restartin")
        output <- exec(
            .Fortran("rwrap_sheetshelf",
                param=param,
                plio=plio, lig=lig, lgm=lgm, mod=mod, obs=obs,
                fut_2100=fut_2100, fut_2200=fut_2200, fut_2300=fut_2300, fut_2400=fut_2400, fut_2500=fut_2500,
                mod_h=mod_h, mod_mask=mod_mask,
                obs_h=obs_h, obs_mask=obs_mask,
                mod_rms=mod_rms,
                PACKAGE=realPackage
                ),
            local=local
            )
    },
    finally=
    {
        setwd(oldwd)
        dyn.unload(dllName(realPackage))
    })

    return (output)
}


runIceModel <- function(...)
{
    runExternal(fun=runIceModelSub, sources='psuice3d.R', local=T, ...)
}
