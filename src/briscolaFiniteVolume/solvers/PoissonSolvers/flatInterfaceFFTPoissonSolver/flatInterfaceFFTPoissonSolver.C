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
    FFTPoissonSolver<stencil>(dict,mesh,&dict),
    normalDir_(FFTPlan().solveDir()),
    localSplit_
    (
        FFTPlan().interfaceIndex()
        - mesh.msh().cast<rectilinearMesh>().globalStarts()[Pstream::myProcNo()][normalDir_]
    ),
    lowerMobility_(0),
    upperMobility_(0)
{}

void flatInterfaceFFTPoissonSolver::maskInterface
(
    colocatedScalarFaceField& field
) const
{
    // Only the interface-normal face slice is touched. A face on an MPI
    // partition boundary is represented on both neighbouring ranks.
    const auto& range = field[normalDir_][0][0].I();
    labelVector lower(range.lower()), upper(range.upper());
    ++upper[normalDir_];

    if (localSplit_ < lower[normalDir_] || localSplit_ >= upper[normalDir_])
        return;

    lower[normalDir_] = localSplit_;
    upper[normalDir_] = localSplit_+1;

    for (label i=lower.x(); i<upper.x(); ++i)
    for (label j=lower.y(); j<upper.y(); ++j)
    for (label k=lower.z(); k<upper.z(); ++k)
        field[normalDir_](i,j,k) = 0.0;
}

void flatInterfaceFFTPoissonSolver::initializeMobility
(
    const colocatedScalarFaceField& vf
)
{
    cachedMobility_.reset(new colocatedScalarFaceField(vf));
    maskInterface(cachedMobility_());
    layerMobilities(cachedMobility_(),lowerMobility_,upperMobility_);
}

void flatInterfaceFFTPoissonSolver::layerMobilities
(
    const colocatedScalarFaceField& mobility,
    scalar& lower,
    scalar& upper
) const
{
    scalar minLower = GREAT, maxLower = -GREAT;
    scalar minUpper = GREAT, maxUpper = -GREAT;
    bool valid = true;

    forAllFaces(mobility, fd, i, j, k)
    {
        const labelVector ijk(i,j,k);
        const label alongNormal = ijk[normalDir_];
        const scalar value = mobility[fd](ijk);

        if (fd == normalDir_ && alongNormal == localSplit_)
        {
            valid = valid && value == 0.0;
        }
        else if (!std::isfinite(value) || value <= 0.0)
        {
            valid = false;
        }
        else if (alongNormal < localSplit_)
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
    if (ddt)
        FatalErrorInFunction
            << "flatInterfaceFFT supports a steady pressure operator"
            << exit(FatalError);

    scalar lowerMobility, upperMobility;
    if (mobility)
    {
        layerMobilities(*mobility, lowerMobility, upperMobility);
    }
    else
    {
        if (!cachedMobility_.valid())
            FatalErrorInFunction
                << "Initialize the frozen mobility or supply a masked coefficient"
                << exit(FatalError);
        mobility = &cachedMobility_();
        lowerMobility = lowerMobility_;
        upperMobility = upperMobility_;
    }

    const scalar rhoLower = 1.0/lowerMobility;
    const scalar rhoUpper = 1.0/upperMobility;
    scalarBlock& rhs = preparedRhs();
    forAllCells(p,i,j,k)
    {
        const labelVector ijk(i,j,k);
        const scalar rho = ijk[normalDir_] < localSplit_ ? rhoLower : rhoUpper;
        rhs(i,j,k) = bPtr ? -(*bPtr)(i,j,k)*rho : 0.0;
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
    scalar tau
)
{
    maskInterface(phiStar);
    enableFlux();
    solve(p,ex::div(phiStar)/(-tau));
    phiStar -= tau*flux();
}

}
}
}
