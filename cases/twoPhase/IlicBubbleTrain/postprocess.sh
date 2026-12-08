#!/bin/bash
set -e

cd "$(dirname "$0")"
export MPLBACKEND=Agg

python3 plotPhaseKineticEnergy.py "$@"
python3 plotBudgetProfiles.py
