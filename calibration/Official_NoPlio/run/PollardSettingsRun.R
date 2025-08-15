# # Copyright (C) 2018 Ben S. Lee
#email: skl5261@psu.edu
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
# Run at Pollard's settings
source("mcmc_source_Tr.R")
setwd("~/work/LeeEtal-PSUICE-3D/R")
source('psuice3d.R')

parPollard <- c(OCFACMULT =     1.0,    # [.3, 1, 3]
                OCFACMULTASE =  1.0,    # [1, 3, 10]
                CALVNICK =      1.0,    # [.5, 1, 2]
                CRHSHELF =      1.0e-5, # [1.e-7, 1.e-5, 1.e-4]
                TAUASTH =    3000.0,    # [1000, 3000, 5000]
                CALVLIQ =     100.0,    # [0, 100, 150]
                CLIFFVMAX =    12.0e3,  # [0.e3, 3.e3, 12.e3]
                FACEMELTRATE = 10.0,    # [3, 10, 30]
                ENHANCESHEET =  1.0,    # [.1, 1, 10]
                ENHANCESHELF =  0.3,    # [.03, .3, 3]
                crhfac =        1.0     # [.01, 1., 100.]
                )

# resultsPollard <- psu3dRun(par=parPollard, runDir="/glade/scratch/bslee/run_pollard")
llhdPollard <-logLlhd_tempered(par=parPollard,
                                 temper=1,
                                 runDir="/glade/scratch/bslee/run_pollard")

save(parPollard ,llhdPollard,file="~/work/LeeEtal-PSUICE-3D/calibration/Official_NoPlio/output/pollardResults.RData")
