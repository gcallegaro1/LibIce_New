#----------------------------------*-sh-*--------------------------------------
# =========                 |
# \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
#  \\    /   O peration     |
#   \\  /    A nd           | Copyright held by original author
#    \\/     M anipulation  |
#------------------------------------------------------------------------------
# License
#     This file is part of OpenFOAM.
#
#     OpenFOAM is free software; you can redistribute it and/or modify it
#     under the terms of the GNU General Public License as published by the
#     Free Software Foundation; either version 2 of the License, or (at your
#     option) any later version.
#
#     OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
#     ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
#     FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
#     for more details.
#
#     You should have received a copy of the GNU General Public License
#     along with OpenFOAM; if not, write to the Free Software Foundation,
#     Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA
#
# Script
#     etc/settings.sh
#
# Description
#     Startup file for OpenFOAM
#     Sourced from OpenFOAM-??/etc/bashrc
#
#------------------------------------------------------------------------------

# prefix to PATH
_foamAddPath()
{
   while [ $# -ge 1 ]
   do
      export PATH=$1:$PATH
      shift
   done
}

# prefix to LD_LIBRARY_PATH
_foamAddLib()
{
   while [ $# -ge 1 ]
   do
      export LD_LIBRARY_PATH=$1:$LD_LIBRARY_PATH
      shift
   done
}


# make directories if they don't already exist
_foamMkDir()
{
   while [ $# -ge 1 ]
   do
      [ -d $1 ] || mkdir -p $1
      shift
   done
}

# Prefix to LD_LIBRARY_PATH
_foamAddLib()
{
    while [ $# -ge 1 ]
    do
        export LD_LIBRARY_PATH=$1:$LD_LIBRARY_PATH
        shift
    done
}

export POLIMI_PROJECT=LibICE
export POLIMI_PROJECT_VERSION=8

export polimiInstall=$HOME/$WM_PROJECT

if [ ! -d "$?POLIMI_INST_DIR" ]
	then
	export POLIMI_INST_DIR=$polimiInstall
fi

export POLIMI_PROJECT_INST=$POLIMI_INST_DIR    #DIR POLIMI_INST_DIR
#export POLIMI_PROJECT_DIR=$WM_PROJECT_INST_DIR/$POLIMI_PROJECT-$POLIMI_PROJECT_VERSION
export POLIMI_PROJECT_DIR=$POLIMI_INST_DIR/$POLIMI_PROJECT-$POLIMI_PROJECT_VERSION

export POLIMI_SRC=$POLIMI_PROJECT_DIR/src
export POLIMI_APP=$POLIMI_PROJECT_DIR/applications
export POLIMI_SOL=$POLIMI_PROJECT_DIR/applications/solvers
export POLIMI_UTIL=$POLIMI_PROJECT_DIR/applications/utilities
export POLIMI_APPBIN=$POLIMI_PROJECT_DIR/applications/bin/$WM_OPTIONS
export POLIMI_LIB=$POLIMI_PROJECT_DIR/lib

export POLIMI_LIBBIN=$POLIMI_PROJECT_DIR/lib/$WM_OPTIONS
#export POLIMI_LIBBIN=$POLIMI_PROJECT_DIR/platforms/$WM_OPTIONS/lib
export POLIMI_TUT=$POLIMI_PROJECT_DIR-tutorials

export PATH=$POLIMI_APPBIN:$PATH

_foamMkDir $POLIMI_APPBIN
_foamMkDir $POLIMI_LIBBIN

#_foamAddLib  $POLIMI_LIBBIN
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:$POLIMI_LIBBIN

alias poli='cd $POLIMI_PROJECT_DIR'
alias polisrc='cd $POLIMI_SRC'
alias poliapp='cd $POLIMI_APP'
alias poliutil='cd $POLIMI_UTIL'
alias polisol='cd $POLIMI_SOL'
alias politut='cd $POLIMI_TUT'

# cleanup environment:
# ~~~~~~~~~~~~~~~~~~~~
unset _foamAddPath
unset _foamAddLib
unset _foamMkDir
