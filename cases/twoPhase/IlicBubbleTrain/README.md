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
averages every timestep after t = 5.5, and ends at t = 15.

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
