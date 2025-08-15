# Copyright (C) 2018 Robert W. Fuller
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
# runner.R

source('roblib.R')

runenv   <- env()
saveFile <- last(commandArgs())

load(saveFile, envir=runenv)

for (source in runenv$sources)    source(source)
#for (lib    in runenv$libraries)  loadLibrary(lib)
#for (dll    in runenv$dlls)       dyn.load(dllName(dll))

runenv$result <- eval(runenv$call)

save(list=ls(all.names=TRUE, envir=runenv), file=saveFile, compression_level=1, envir=runenv)
