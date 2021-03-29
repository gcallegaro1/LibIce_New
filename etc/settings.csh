# prefix to PATH
alias _foamAddPath 'set path=(\!* $path)'
# prefix to LD_LIBRARY_PATH
alias _foamAddLib 'setenv LD_LIBRARY_PATH \!*\:${LD_LIBRARY_PATH}'
# make directory if it doesn't already exist
alias _foamMkDir 'if ( ! -d \!* ) mkdir -p \!*'

setenv POLIMI_PROJECT LibICE 
setenv POLIMI_PROJECT_VERSION 2.2.x
set polimiInstall = $HOME/$WM_PROJECT

if ( ! $?POLIMI_INST_DIR ) setenv POLIMI_INST_DIR $polimiInstall
setenv POLIMI_PROJECT_INST_DIR POLIMI_INST_DIR
setenv POLIMI_PROJECT_DIR $WM_PROJECT_INST_DIR/$POLIMI_PROJECT-$POLIMI_PROJECT_VERSION

setenv POLIMI_SRC       $POLIMI_PROJECT_DIR/src
setenv POLIMI_APP       $POLIMI_PROJECT_DIR/applications
setenv POLIMI_SOL       $POLIMI_PROJECT_DIR/applications/solvers
setenv POLIMI_UTIL      $POLIMI_PROJECT_DIR/applications/utilities
setenv POLIMI_APPBIN    $POLIMI_PROJECT_DIR/applications/bin/$WM_OPTIONS
setenv POLIMI_LIB       $POLIMI_PROJECT_DIR/lib
setenv POLIMI_LIBBIN    $POLIMI_PROJECT_DIR/lib/$WM_OPTIONS

#_foamAddPath $POLIMI_APPBIN
#_foamAddLib  $POLIMI_LIBBIN

set path=($POLIMI_APPBIN $path)

_foamMkDir $POLIMI_APPBIN
_foamMkDir $POLIMI_LIBBIN

alias poli 'cd $POLIMI_PROJECT_DIR'
alias polisrc 'cd $POLIMI_SRC'
alias poliapp 'cd $POLIMI_APP'
alias poliutil 'cd $POLIMI_UTIL'
alias polisol 'cd $POLIMI_SOL'


# cleanup environment:
# ~~~~~~~~~~~~~~~~~~~~
unalias _foamAddPath
unalias _foamAddLib
unalias _foamMkDir
