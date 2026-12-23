# Damped stratified channel flow

The staggered case uses a flat-interface FFT pressure projection. The VOF
field is frozen and the interface must coincide with an internal mesh face.
The pressure mobility and predicted volume flux vanish at the interface-normal
faces. Each constant-density layer has its own pressure gauge.

## Run

After building Briscola and setting its usual environment, prepare a case with

```sh
./prep.sh staggered 16 4
mpirun -np 16 briscolaStaggeredTwoPhase -parallel
```

The second argument is the number of wall-normal cells per brick (four bricks),
and the third is the geometric grading factor. Use a grading factor of 1 for a
uniform mesh. The preparation script generates the mesh and solver dictionaries
and builds the case-specific library.

The staggered pressure configuration is generated as

```
p
{
    type flatInterfaceFFT;
    normal   (0 1 0);
    position 0;
}
```

The position is measured along the specified unit normal. The transverse
directions must be uniform and the outer normal boundaries must have homogeneous
Neumann pressure conditions. Both layers must have constant positive pressure
mobility. The two independent wall-normal tridiagonal blocks are solved using
one FFT transform cycle per pressure stage. The frozen face-mobility field
is initialized and checked once. The tridiagonal matrix factors are reused
for subsequent projections. Reinitialization is available if layer mobility changes.

The colocated preparation mode uses the original split pressure solver.
The staggered case uses harmonic face viscosity for the two constant-viscosity
layers to represent the normal shear stress across the interface.

## Verification

The manufactured discrete pressure test is available through the normal Briscola
test build as `FFTPoissonSolverFlatInterface`. It checks pressure-corrected fluxes
and the discrete Poisson residual on a graded mesh with a mobility ratio of 1000.
It also tests an interface within a rank, repeated cached solves, masked
predictor flux, and changed layer mobilities including cache reinitialization.

The pressure values on opposite sides have independent gauges. Interface pressure
jumps and interfacial pressure-work statistics require a consistent treatment of
the constraint reaction and pressure gradient in any subsequent postprocessing.
