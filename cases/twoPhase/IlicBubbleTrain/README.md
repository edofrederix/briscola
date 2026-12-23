# Ilic bubble train

This case follows the regular bubble-train benchmark of Ilic, Wörner and Cacuci
(2004). A spherical gas bubble of diameter 0.25 starts at rest in a unit cube on
a 64 × 64 × 64 mesh. Gravity points along negative x, so the bubble rises along
positive x. The x and z directions are periodic and the y walls are no-slip.
Phase 1 is liquid and phase 2 is gas; `alpha` is the gas volume fraction.

With the BRISCOLA environment variable set and the OpenFOAM environment loaded,
run from this directory:

```sh
./prep.sh
mpirun -np 64 briscolaStaggeredTwoPhase -parallel
```

The decomposition is 4 × 4 × 4. The case starts at time zero, averages liquid
and gas primitive fields every timestep after t = 5.5, and ends at t = 15.

The phase kinetic-energy history is written in
`postProcessing/phaseKineticEnergy/phaseKineticEnergy.dat`. The `Ugas_x` column
gives the volume-averaged gas rise velocity. The `xg`, `yg`, and `zg` columns
give the volume-weighted gas centroid.

The IlicBudgetProfiles function object writes per-rank CSV rows to
`postProcessing/IlicBudgetProfiles/liquid_primitives_rank_<rank>.csv` at the two
spanwise 'stations' z = 31.5/64 and z = 39.5/64. It exports gas and liquid
budget primitives.

Use `./clean.sh` before rerunning if you want to remove previous run outputs and
rebuild the case library. A run started from time zero replaces the
kinetic-energy history at its first sample.

## Post-processing

After a full run, use `python3 plot.py` to generate phase kinetic-energy and
velocity histories and plots of the streamwise-averaged liquid fraction,
velocity, TKE and interface budget terms at both stations. Primitive moments are
averaged in x and, where necessary, linearly interpolated in z before forming
conditional statistics or assembling the budgets. The plots are saved as PDF
files by default. Use `--png` for additional PNG copies. Use these options to
plot one data family:

```sh
python3 plot.py --history-only
python3 plot.py --profiles-only
```

The `bubble_trajectory_vs_time.pdf` figure and `bubble_trajectory.csv` contain
the centroid history, rise distance and (in the CSV) net streamwise boundary
crossings from the first available centroid sample. The
`phase_statistics_station_*.pdf` figures show phase fractions, phase-weighted
mean rise velocity, conditional TKE and the three RMS velocity components for
both phases. The `diffusion_station_*.pdf` files show pressure diffusion,
viscous diffusion and turbulent transport in separate panels. They use the
phase-weighted budget signs and the case units, with no friction-velocity
normalization. The plots use the exported Briscola derivatives and
streamwise-averaged moments.
