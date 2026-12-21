#include "budgetPrimitivesStaggeredTwoPhase.H"
#include "Time.H"
#include "addToRunTimeSelectionTable.H"

#undef NoRepository
#include "incompressibleTwoPhaseModel.H"
#define NoRepository

namespace Foam
{
namespace briscola
{
namespace fv
{
namespace functionObjects
{

defineTypeNameAndDebug(budgetPrimitivesStaggeredTwoPhase, 0);

addToRunTimeSelectionTable
(
    functionObject,
    budgetPrimitivesStaggeredTwoPhase,
    dictionary
);

budgetPrimitivesStaggeredTwoPhase::budgetPrimitivesStaggeredTwoPhase
(
    const word& name,
    const Time& runTime,
    const dictionary& dict
)
:
    briscolaFunctionObject(name, runTime, dict),
    samplingSteps_(dict.lookupOrDefault<label>("samplingSteps", 1)),
    fvMsh_(runTime.lookupObject<fvMesh>("briscolaMeshDict")),
    tpm_(fvMsh_.db().lookupObjectRef<twoPhaseModel>("briscolaTwoPhaseDict")),
    U_(fvMsh_.db().lookupObject<staggeredScalarField>("U")),
    phi_("budgetVelocityFlux", fvMsh_),
    Uc_(fvMsh_.db().lookupObject<colocatedVectorField>("Uc")),
    p_(fvMsh_.db().lookupObject<colocatedScalarField>("p")),
    f1_
    (
        "f1",
        fvMsh_,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE,
        true
    ),
    f2_(tpm_.alpha()),
    rho1_(tpm_.cast<const incompressibleTwoPhaseModel<staggered>>().rho1()),
    rho2_(tpm_.cast<const incompressibleTwoPhaseModel<staggered>>().rho2()),
    mu1_(tpm_.dict().lookup<scalar>("mu1")),
    mu2_(tpm_.dict().lookup<scalar>("mu2")),
    rho_
    (
        "rhoBudget",
        fvMsh_,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE,
        true
    ),
    mu_
    (
        "muBudget",
        fvMsh_,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE,
        true
    ),
    si_
    (
        "surfaceAccelerationBudget",
        fvMsh_,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE,
        true
    ),
    drive_
    (
        "driveAccelerationBudget",
        fvMsh_,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE,
        true
    ),
    djui_
    (
        "djuiBudget",
        fvMsh_,
        IOobject::NO_READ,
        IOobject::NO_WRITE,
        true
    ),
    Sij_
    (
        "SijBudget",
        fvMsh_,
        IOobject::NO_READ,
        IOobject::NO_WRITE,
        true
    ),
    bp1_(*this, f1_, 1),
    bp2_(*this, f2_, 2)
{
    if (samplingSteps_ < 1)
        FatalIOErrorInFunction(dict)
            << "samplingSteps must be at least one" << exit(FatalIOError);

    f1_ = Zero;
    rho_ = Zero;
    mu_ = Zero;
    si_ = Zero;
    drive_ = Zero;
    djui_ = Zero;
    Sij_ = Zero;
}

budgetPrimitivesStaggeredTwoPhase::~budgetPrimitivesStaggeredTwoPhase()
{}

bool budgetPrimitivesStaggeredTwoPhase::execute()
{
    // At startup the solver has not yet initialized the staggered density.
    if (runTime_.value() <= runTime_.startTime().value())
        return true;

    if (runTime_.timeIndex() % samplingSteps_ != 0)
        return true;

    const auto& model = tpm_.cast<incompressibleTwoPhaseModel<staggered>>();
    phi_ = ex::coloFaceFlux(U_);

    // Phase indicators and mixture properties.  The primary TKE budget uses
    // the one-fluid Frederix variables q=p/rho_mix and nu=mu_mix/rho_mix.
    f1_ = 1.0 - f2_;
    f1_.correctBoundaryConditions();

    rho_ = f1_*rho1_ + f2_*rho2_;
    const colocatedScalarFaceField muFace(ex::coloFaceInterp(model.mu()));
    forAllCells(mu_, i, j, k)
    {
        const labelVector cell(i,j,k);
        scalar sum = 0;
        forAll(muFace, d)
            sum += muFace[d](cell) + muFace[d](upperNeighbor(cell,d));
        mu_(i,j,k) = sum/(2*muFace.size());
    }
    rho_.correctBoundaryConditions();
    mu_.correctBoundaryConditions();

    // Store velocity component in the row and derivative direction in the
    // column. The Gauss gradient returns the opposite index order.
    djui_ = T(ex::grad(Uc_));
    djui_.correctBoundaryConditions();
    Sij_ = 0.5*(djui_ + T(djui_));
    Sij_.correctBoundaryConditions();

    // Follow the staggered momentum correction, then colocate acceleration.
    const staggeredScalarField v(1.0/model.rho());
    si_ = ex::reconstruct(ex::stagReconstruct(tpm_.flux())*v);
    si_.correctBoundaryConditions();

    const auto& source =
        fvMsh_.db().lookupObject<staggeredScalarField>("source");
    drive_ = ex::reconstruct((source + model.buoyancy())*v);
    drive_.correctBoundaryConditions();

    bp1_.correct();
    bp2_.correct();

    return true;
}

bool budgetPrimitivesStaggeredTwoPhase::write()
{
    return true;
}

bool budgetPrimitivesStaggeredTwoPhase::end()
{
    return true;
}

}
}
}
}
