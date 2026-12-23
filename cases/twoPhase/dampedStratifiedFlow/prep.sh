#!/bin/bash

set -e

# Simulation mode (colocated or staggered)
MODE=${1:-colocated}

# Number of cells in the y-direction per brick (i.e., a quarter of the channel
# height)
NY=${2:-16}

# Grading factor
G=${3:-4}

# Height of a brick (hardcoded)
L=0.025

##

if [[ ! $NY =~ ^[0-9]+$ ]] || (( NY < 1 )); then
    echo "Invalid number of cells"
    exit 1
fi

GI=$(echo "print(1.0/$G)" | python3)

R=$(echo "print(1.0 if $NY == 1 else $G**(1.0/($NY-1.0)))" | python3)

DY=$(echo "print($L/$NY if $R == 1 else $L*($R-1.0)/($G*$R - 1.0))" | python3)
DY2=$(echo "print($DY*2.0)" | python3)
DYHALF=$(echo "print($DY*0.5)" | python3)

NX=$(echo "print($NY*4)" | python3)
NZ=$(echo "print($NY*2)" | python3)

case "$MODE" in

    colocated)

        # Damp the cell centers on both sides of the interface, so we need a
        # thickness of two cells

        m4 -DVARTHICKNESS=$DY2 -DVARNX=$NX -DVARNY=$NY -DVARNZ=$NZ \
            -DVARG=$G -DVARGI=$GI \
            system/briscolaMeshDict.m4 > system/briscolaMeshDict

        m4 system/briscolaSolverDict.m4 > system/briscolaSolverDict

        ;;

    staggered)

        # Select only the y-faces at the interface. A slab thinner than one
        # cell excludes the tangential cell centres even on a uniform grid.

        m4 -DVARTHICKNESS=$DYHALF -DVARNX=$NX -DVARNY=$NY -DVARNZ=$NZ \
            -DVARG=$G -DVARGI=$GI \
            system/briscolaMeshDict.m4 > system/briscolaMeshDict

        m4 -DVARFLATINTERFACE system/briscolaSolverDict.m4 > system/briscolaSolverDict

        ;;

    *)

        echo "Invalid mode (colocated or staggered)"
        exit 1

esac

echo "Mode = $MODE"

cmake -S code -B code/build && cmake --build code/build
