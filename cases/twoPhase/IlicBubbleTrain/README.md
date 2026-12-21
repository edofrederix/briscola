# Ilic bubble train

This case follows the regular bubble-train benchmark of Ilic, Wörner and
Cacuci (2004). A spherical gas bubble of diameter 0.25 starts at rest in
a unit cube on a 64 × 64 × 64 mesh. Gravity points along negative x, so
the bubble rises along positive x. The x and z directions are periodic
and the y walls are no-slip. Phase 1 is liquid and phase 2 is gas;
`alpha` is the gas volume fraction.

With Briscola and its OpenFOAM environment loaded, run from this directory:

```sh
./prep.sh
mpirun -np 64 briscolaStaggeredTwoPhase -parallel
```

The manual decomposition is 4 × 4 × 4. The case starts at time zero,
averages liquid and gas primitive fields every timestep after t = 5.5,
and ends at t = 15.

The phase kinetic-energy history is written under
`postProcessing/phaseKineticEnergy/`. Its `Ugas_x` column gives the
volume-averaged gas rise velocity. The profile exporter writes per-rank
CSV rows of liquid Frederix primitives under `postProcessing/IlicBudgetProfiles/`
at the two spanwise stations z = 31.5/64 and z = 39.5/64. It skips export
if the run ends before averaging begins. The stations assume the default
mesh. The CSV schema includes scalar pressure transport and separate
total and pressure-only interface moments.

Use `./clean.sh` before rerunning if you want to remove previous run
outputs and rebuild the case library. A run started from time zero
replaces the kinetic-energy history at its first sample.

## Post-processing

After a full run, use `python3 plot.py` from the case directory with
Python 3, NumPy and Matplotlib.
It generates phase kinetic-energy and velocity histories and plots the
streamwise-averaged liquid fraction, velocity, TKE and Frederix interface
terms at both stations. The plots use the repository's shared figure
style and are saved as PDF files by default. Use `--png` for additional PNG copies.
Use these options to plot one data family:

```sh
python3 plot.py --history-only
python3 plot.py --profiles-only
```

The `diffusion_station_*.pdf` files show pressure diffusion, viscous
diffusion and turbulent transport in separate panels. They use the
phase-weighted Frederix budget signs and the case units, with no
friction-velocity normalization. The plots use the exported Briscola
derivatives and streamwise-averaged moments.

For an external Basilisk comparison, run
`python3 plot.py --log /path/to/basilisk.stderr`. Use a log from the same
benchmark setup and units. The script overlays the gas rise velocity and
exports velocity differences over the common time interval. An optional
`--ref-ub VALUE` draws a supplied reference rise velocity. Use `--dat`
or `--profiles` to read alternative outputs, and
`--out` to select the history plot directory. The profile plots are
diagnostics for the Briscola run. Generated figures and comparison data
are stored in the relevant post-processing directories.
