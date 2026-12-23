#!/bin/bash

source $FOAM_SRC/../bin/tools/CleanFunctions

cleanCase

rm -fr briscola*.vtk.series code/build system/briscolaMeshDict system/briscolaSolverDict
