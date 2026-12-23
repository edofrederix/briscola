#include "arguments.H"
#include "Time.H"
#include "flatInterfaceFFTPoissonSolver.H"
#include "fv.H"
#include "mathematicalConstants.H"
#include <cmath>

using namespace Foam;
using namespace briscola;
using namespace fv;

int main(int argc, char *argv[])
{
    #include "createParallelBriscolaCase.H"
    #include "createBriscolaTime.H"

    IOdictionary meshDict
    (
        IOobject(runTime.system()/"briscolaMeshDict", runTime,
                 IOobject::MUST_READ, IOobject::NO_WRITE, false)
    );
    fvMesh fvMsh(meshDict, runTime);
    colocatedScalarField p
    (
        "p", fvMsh, IOobject::MUST_READ, IOobject::NO_WRITE, true
    );

    dictionary dict;
    dict.add("type",word("flatInterfaceFFT"));
    dict.add("normal",vector(0,1,0));
    dict.add("position",scalar(0));
    autoPtr<PoissonSolver<stencil,scalar,colocated>> solver =
        PoissonSolver<stencil,scalar,colocated>::New(dict,fvMsh);
    solver->enableFlux();

    const auto& metrics = fvMsh.metrics<colocated>();
    const auto& cc = metrics.cellCenters();
    const auto& fc = metrics.faceCenters();
    const scalar pi = constant::mathematical::pi;

    // Include a horizontal zero mode and two nonzero Fourier modes.
    // Different constant pressure offsets exercise the independent gauges.
    forAllCells(p,i,j,k)
    {
        const vector c = cc(i,j,k);
        p(i,j,k) =
            (c.y() < 0 ? 50.0 : -20.0)
          + 0.3*std::cos(pi*c.y()/0.05)
          + std::cos(2*pi*c.x()/0.4)*(1 + 10*c.y())
          + std::sin(2*pi*c.z()/0.2);
    }
    p.correctBoundaryConditions();

    colocatedScalarFaceField mobility(metrics.faceAreas());
    forAllFaces(mobility,fd,i,j,k)
    {
        const labelVector ijk(i,j,k);
        const scalar y = fc[fd](ijk).y();
        mobility[fd](ijk) =
            Foam::mag(y) < 1e-12 ? 0.0 : (y < 0 ? 0.001 : 1.0);
    }

    const colocatedScalarFaceField reference
    (
        mobility*ex::faceGrad(p)*metrics.faceAreas()
    );
    const colocatedScalarField rhs(-ex::div(reference));

    p = Zero;
    p.correctBoundaryConditions();
    solver->solve(p, rhs, mobility);

    scalar fluxError = 0, fluxScale = 0;
    forAllFaces(reference,fd,i,j,k)
    {
        const labelVector ijk(i,j,k);
        fluxError = Foam::max
        (
            fluxError, Foam::mag(solver->flux()[fd](ijk)-reference[fd](ijk))
        );
        fluxScale = Foam::max(fluxScale, Foam::mag(reference[fd](ijk)));
    }

    const colocatedScalarField residual(ex::div(solver->flux()) + rhs);
    scalar residualMax = 0, rhsScale = 0;
    forAllCells(residual,i,j,k)
    {
        residualMax = Foam::max(residualMax, Foam::mag(residual(i,j,k)));
        rhsScale = Foam::max(rhsScale, Foam::mag(rhs(i,j,k)));
    }
    reduce(fluxError, maxOp<scalar>());
    reduce(fluxScale, maxOp<scalar>());
    reduce(residualMax, maxOp<scalar>());
    reduce(rhsScale, maxOp<scalar>());
    Info<< "Relative flux error: " << fluxError/fluxScale << nl
        << "Relative residual: " << residualMax/rhsScale << endl;

    if (fluxError > 1e-10*fluxScale || residualMax > 1e-10*rhsScale)
        FatalErrorInFunction << "Two-layer FFT test failed" << exit(FatalError);

    Info<< "Two-layer FFT test passed" << endl;
}
