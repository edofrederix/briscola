#include "arguments.H"
#include "Time.H"
#include "flatInterfaceFFTPoissonSolver.H"
#include "fv.H"
#include "mathematicalConstants.H"
#include <cmath>

using namespace Foam;
using namespace briscola;
using namespace fv;

scalar fluxError
(
    const colocatedScalarFaceField& actual,
    const colocatedScalarFaceField& reference
)
{
    scalar error=0, scale=0;
    forAllFaces(reference,fd,i,j,k)
    {
        const labelVector ijk(i,j,k);
        error=Foam::max(error,Foam::mag(actual[fd](ijk)-reference[fd](ijk)));
        scale=Foam::max(scale,Foam::mag(reference[fd](ijk)));
    }
    reduce(error,maxOp<scalar>());
    reduce(scale,maxOp<scalar>());
    return error/Foam::max(scale,SMALL);
}

void check
(
    const flatInterfaceFFTPoissonSolver& solver,
    const colocatedScalarField& p,
    const colocatedScalarFaceField& mobility,
    const colocatedScalarFaceField& reference,
    const colocatedScalarField& rhs,
    const char* description
)
{
    const scalar fError=fluxError(solver.flux(),reference);
    const colocatedScalarFaceField pressureFlux
    (
        mobility*ex::faceGrad(p)*p.fvMsh().metrics<colocated>().faceAreas()
    );
    const scalar pError=fluxError(pressureFlux,reference);
    const colocatedScalarField residual(ex::div(solver.flux())+rhs);
    scalar res=0, scale=0;
    forAllCells(residual,i,j,k)
    {
        res=Foam::max(res,Foam::mag(residual(i,j,k)));
        scale=Foam::max(scale,Foam::mag(rhs(i,j,k)));
    }
    reduce(res,maxOp<scalar>());
    reduce(scale,maxOp<scalar>());
    const scalar rError=res/Foam::max(scale,SMALL);

    Info<< description << " relative flux error: " << fError
        << ", pressure-gradient error: " << pError
        << ", relative residual: " << rError << endl;
    if (fError>1e-10 || pError>1e-10 || rError>1e-10)
        FatalErrorInFunction << "Two-layer FFT test failed" << exit(FatalError);
}

int main(int argc, char *argv[])
{
    #include "createParallelBriscolaCase.H"
    #include "createBriscolaTime.H"

    IOdictionary meshDict
    (
        IOobject(runTime.system()/"briscolaMeshDict",runTime,
                 IOobject::MUST_READ,IOobject::NO_WRITE,false)
    );
    fvMesh fvMsh(meshDict,runTime);
    colocatedScalarField p("p",fvMsh,IOobject::MUST_READ,IOobject::NO_WRITE,true);

    const auto& metrics=fvMsh.metrics<colocated>();
    const auto& cc=metrics.cellCenters();
    const auto& fc=metrics.faceCenters();
    const auto& fa=metrics.faceAreas();
    const auto& mesh=fvMsh.msh().cast<rectilinearMesh>();
    const vector normal(0,1,0);
    const vector localNormal=mesh.base() & normal;
    label dir=-1;
    for (label d=0; d<3; ++d)
        if (Foam::mag(localNormal[d])>0.999)
            dir=d;
    const scalar pi=constant::mathematical::pi;

    // First plane lies on a processor boundary. The second cuts a local
    // brick, exercising the cached slice and non-central pressure blocks.
    const scalar positions[2]=
    {
        0,
        localNormal[dir]*mesh.globalPoints()[dir][mesh.N()[dir]/2-3]
    };
    for (const scalar position : positions)
    {
        Info<< "Interface position: " << position << endl;
        dictionary dict;
        dict.add("type",word("flatInterfaceFFT"));
        dict.add("normal",normal);
        dict.add("position",position);
        autoPtr<PoissonSolver<stencil,scalar,colocated>> pressure =
            PoissonSolver<stencil,scalar,colocated>::New(dict,fvMsh);
        auto& solver=dynamic_cast<flatInterfaceFFTPoissonSolver&>(pressure());
        solver.enableFlux();

        forAllCells(p,i,j,k)
        {
            const vector c=cc(i,j,k);
            p(i,j,k)=(c.y()<position ? 50.0 : -20.0)
                +0.3*std::cos(pi*c.y()/0.05)
                +std::cos(2*pi*c.x()/0.4)*(1+10*c.y())
                +std::sin(2*pi*c.z()/0.2);
        }
        p.correctBoundaryConditions();
        const colocatedScalarField exact(p);

        colocatedScalarFaceField unmasked(fa), masked(fa);
        forAllFaces(masked,fd,i,j,k)
        {
            const labelVector ijk(i,j,k);
            const scalar y=fc[fd](ijk).y();
            const bool atInterface=fd==dir && Foam::mag(y-position)<1e-12;
            unmasked[fd](ijk)=atInterface ? 0.37 : (y<position ? 0.001 : 1.0);
            masked[fd](ijk)=atInterface ? 0.0 : unmasked[fd](ijk);
        }
        const colocatedScalarFaceField reference(masked*ex::faceGrad(exact)*fa);
        const colocatedScalarField rhs(-ex::div(reference));

        p=Zero;
        p.correctBoundaryConditions();
        solver.solve(p,rhs,masked);
        check(solver,p,masked,reference,rhs,"Explicit mobility");

        solver.initializeMobility(unmasked);
        p=Zero;
        p.correctBoundaryConditions();
        solver.solve(p,rhs);
        check(solver,p,masked,reference,rhs,"Cached mobility");

        const colocatedScalarFaceField scaledReference(1.7*reference);
        const colocatedScalarField scaledRhs(1.7*rhs);
        solver.solve(p,scaledRhs);
        check(solver,p,masked,scaledReference,scaledRhs,"Repeated cached solve");

        // A predictor with non-zero interface flux must be masked before
        // applying the pressure projection.
        const scalar tau=0.01;
        colocatedScalarFaceField phiStar(tau*reference);
        forAllFaces(phiStar,fd,i,j,k)
        {
            const labelVector ijk(i,j,k);
            if (fd==dir && Foam::mag(fc[fd](ijk).y()-position)<1e-12)
                phiStar[fd](ijk)=0.03*fa[fd](ijk);
        }
        solver.project(p,phiStar,tau);
        scalar maxFlux=0, maxDiv=0;
        forAllFaces(phiStar,fd,i,j,k)
            maxFlux=Foam::max(maxFlux,Foam::mag(phiStar[fd](i,j,k)));
        const colocatedScalarField divU(ex::div(phiStar));
        forAllCells(divU,i,j,k)
            maxDiv=Foam::max(maxDiv,Foam::mag(divU(i,j,k)));
        reduce(maxFlux,maxOp<scalar>());
        reduce(maxDiv,maxOp<scalar>());
        Info<< "Masked predictor max corrected flux: " << maxFlux
            << ", max divergence: " << maxDiv << endl;
        if (maxFlux>1e-12 || maxDiv>1e-10)
            FatalErrorInFunction << "Masked predictor projection failed" << exit(FatalError);

        // Reinitialization changes coefficient magnitude and density ratio.
        // Compare unweighted-pressure-gradient-derived flux as well as the
        // solver flux so stale cached coefficients cannot pass this check.
        forAllFaces(masked,fd,i,j,k)
        {
            const labelVector ijk(i,j,k);
            const scalar factor=fc[fd](ijk).y()<position ? 2.0 : 0.5;
            unmasked[fd](ijk)*=factor;
            masked[fd](ijk)*=factor;
        }
        const colocatedScalarFaceField changedReference(masked*ex::faceGrad(exact)*fa);
        const colocatedScalarField changedRhs(-ex::div(changedReference));

        solver.solve(p,changedRhs,masked);
        check(solver,p,masked,changedReference,changedRhs,"Changed explicit mobility");
        solver.initializeMobility(unmasked);
        solver.solve(p,changedRhs);
        check(solver,p,masked,changedReference,changedRhs,"Reinitialized cache");
    }
    Info<< "Two-layer FFT test passed" << endl;
}
