#include "flatInterfaceFFTPoissonSolver.H"
#include "fv.H"
#include <cmath>

namespace Foam
{
namespace briscola
{
namespace fv
{

defineTypeNameAndDebug(flatInterfaceFFTPoissonSolver,0);

PoissonSolver<stencil,scalar,colocated>::
adddictionaryConstructorToTable<flatInterfaceFFTPoissonSolver>
    addFlatInterfaceFFTPoissonSolverConstructorToTable_;

flatInterfaceFFTPoissonSolver::flatInterfaceFFTPoissonSolver
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    FFTPoissonSolver<stencil>(dict,mesh,&dict)
{}

void flatInterfaceFFTPoissonSolver::maskInterface(colocatedScalarFaceField& field) const
{
    const label dir = FFTPlan().solveDir();
    const label localIndex = FFTPlan().interfaceIndex()
      - fvMsh().msh().cast<rectilinearMesh>().globalStarts()[Pstream::myProcNo()][dir];

    forAllFaces(field, fd, i, j, k)
    {
        const labelVector ijk(i,j,k);
        if (fd == dir && ijk[dir] == localIndex)
            field[fd](ijk) = 0.0;
    }
}

void flatInterfaceFFTPoissonSolver::layerMobilities
(
    const colocatedScalarFaceField& mobility,
    scalar& lower,
    scalar& upper
) const
{
    const label dir = FFTPlan().solveDir();
    const label split = FFTPlan().interfaceIndex();
    const label start = fvMsh().msh().cast<rectilinearMesh>()
        .globalStarts()[Pstream::myProcNo()][dir];

    scalar minLower = GREAT, maxLower = -GREAT;
    scalar minUpper = GREAT, maxUpper = -GREAT;
    bool valid = true;

    forAllFaces(mobility, fd, i, j, k)
    {
        const labelVector ijk(i,j,k);
        const label jGlobal = start + ijk[dir];
        const scalar value = mobility[fd](ijk);

        if (fd == dir && jGlobal == split)
        {
            valid = valid && value == 0.0;
        }
        else if (!std::isfinite(value) || value <= 0.0)
        {
            valid = false;
        }
        else if (jGlobal < split)
        {
            minLower = Foam::min(minLower, value);
            maxLower = Foam::max(maxLower, value);
        }
        else
        {
            minUpper = Foam::min(minUpper, value);
            maxUpper = Foam::max(maxUpper, value);
        }
    }

    reduce(valid, andOp<bool>());
    reduce(minLower, minOp<scalar>());
    reduce(maxLower, maxOp<scalar>());
    reduce(minUpper, minOp<scalar>());
    reduce(maxUpper, maxOp<scalar>());

    if (!valid || minLower <= 0 || minUpper <= 0
        || maxLower <= 0 || maxUpper <= 0
        || maxLower-minLower > 1e-10*maxLower
        || maxUpper-minUpper > 1e-10*maxUpper)
    {
        FatalErrorInFunction
            << "The flat-interface FFT solver requires positive constant "
            << "mobility in each layer and zero mobility at the interface"
            << exit(FatalError);
    }

    lower = maxLower;
    upper = maxUpper;
}

void flatInterfaceFFTPoissonSolver::solve
(
    colocatedScalarField& p,
    const colocatedScalarField* bPtr,
    const colocatedScalarFaceField* mobility,
    bool ddt,
    scalar dtFrac
)
{
    if (!mobility || ddt)
        FatalErrorInFunction
            << "flatInterfaceFFT requires masked mobility and a steady pressure operator"
            << exit(FatalError);

    scalar lowerMobility, upperMobility;
    layerMobilities(*mobility, lowerMobility, upperMobility);

    const label dir = FFTPlan().solveDir();
    const label localSplit = FFTPlan().interfaceIndex()
        - fvMsh().msh().cast<rectilinearMesh>().globalStarts()[Pstream::myProcNo()][dir];
    scalarBlock& rhs = preparedRhs();
    forAllCells(p,i,j,k)
    {
        const labelVector ijk(i,j,k);
        const scalar beta = ijk[dir] < localSplit ? lowerMobility : upperMobility;
        rhs(i,j,k) = bPtr ? -(*bPtr)(i,j,k)/beta : 0.0;
    }

    solvePrepared(p,false,dtFrac);

    Info<< "flatInterfaceFFT: Solving for colocated " << p.name()
        << ", residual = 0, nIter = 1" << endl;
    if (computeFlux())
        fluxPtr_ = ex::faceGrad(p)*p.fvMsh().metrics<colocated>().faceAreas()*(*mobility);
}

void flatInterfaceFFTPoissonSolver::project
(
    colocatedScalarField& p,
    colocatedScalarFaceField& phiStar,
    const colocatedScalarFaceField& vf,
    scalar tau
)
{
    colocatedScalarFaceField mobility(vf);
    maskInterface(mobility);
    maskInterface(phiStar);
    enableFlux();
    solve(p,ex::div(phiStar)/(-tau),mobility);
    phiStar -= tau*flux();
}

}
}
}
