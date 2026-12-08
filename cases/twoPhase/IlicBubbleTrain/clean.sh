#!/bin/bash

if [ -n "$FOAM_SRC" ] && [ -f "$FOAM_SRC/../bin/tools/CleanFunctions" ]; then
    source "$FOAM_SRC/../bin/tools/CleanFunctions"
    cleanCase
fi

rm -rf code/build postProcessing
rm -f log.* briscola*.vtk.series *.pdf
