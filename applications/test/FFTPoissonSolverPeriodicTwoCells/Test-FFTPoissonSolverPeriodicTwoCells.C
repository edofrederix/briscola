#include "arguments.H"
#include "Time.H"
#include "FFTPoissonSolver.H"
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
    fvMesh fvMsh(meshDict,runTime);
    colocatedScalarField p
    (
        "p",fvMsh,IOobject::MUST_READ,IOobject::NO_WRITE,true
    );
    const auto& metrics = fvMsh.metrics<colocated>();
    const auto& cc = metrics.cellCenters();
    const scalar pi = constant::mathematical::pi;

    // Two cells in the periodic solve direction. The east and west
    // neighbours coincide, and both conductances must be included.
    forAllCells(p,i,j,k)
    {
        const vector c=cc(i,j,k);
        p(i,j,k)=std::sin(2*pi*c.x()/2.1)
            *(1+0.2*std::cos(pi*(c.y()+1.05)/2.1))
            +std::cos(pi*(c.z()+1.05)/2.1);
    }
    p.correctBoundaryConditions();
    const colocatedScalarFaceField reference(ex::faceGrad(p)*metrics.faceAreas());
    const colocatedScalarField rhs(-ex::div(reference));
    FFTPoissonSolver<stencil> solver(fvMsh);
    solver.enableFlux();
    p=Zero;
    p.correctBoundaryConditions();
    solver.solve(p,rhs);

    scalar error=0, scale=0;
    forAllFaces(reference,fd,i,j,k)
    {
        const labelVector ijk(i,j,k);
        error=Foam::max(error,Foam::mag(solver.flux()[fd](ijk)-reference[fd](ijk)));
        scale=Foam::max(scale,Foam::mag(reference[fd](ijk)));
    }
    const colocatedScalarField residual(ex::div(solver.flux())+rhs);
    scalar res=0, rhsScale=0;
    forAllCells(residual,i,j,k)
    {
        res=Foam::max(res,Foam::mag(residual(i,j,k)));
        rhsScale=Foam::max(rhsScale,Foam::mag(rhs(i,j,k)));
    }
    Info<< "Relative flux error: " << error/scale << nl
        << "Relative residual: " << res/rhsScale << endl;
    if (error>1e-10*scale || res>1e-10*rhsScale)
        FatalErrorInFunction << "Two-cell periodic FFT test failed" << exit(FatalError);

    Info<< "Two-cell periodic FFT test passed" << endl;
}
