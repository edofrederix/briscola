#ifndef phaseBudgetPrimitives_H
#define phaseBudgetPrimitives_H

#include "dictionary.H"
#include "meshFields.H"
#include "exSchemes.H"

namespace Foam
{
namespace briscola
{
namespace fv
{
namespace functionObjects
{

class budgetPrimitivesStaggeredTwoPhase;

class phaseBudgetPrimitives
{
    const budgetPrimitivesStaggeredTwoPhase& bp_;
    const fvMesh& fvMsh_;

    // Pure-phase properties (used only by the retained Kataoka/phase-specific
    // compatibility fields).
    const scalar rhoPhase_;
    const scalar muPhase_;

    // Primitive input fields.
    const colocatedScalarField& f_;
    const colocatedVectorField& Uc_;
    const colocatedScalarField& p_;
    const colocatedScalarField& rhoMix_;
    const colocatedScalarField& muMix_;
    const colocatedVectorField& si_;
    const colocatedVectorField& drive_;
    const colocatedTensorField& Sij_;
    const colocatedTensorField& djui_;

    // ------------------------------------------------------------------
    // Kinematic phase-conditioned primitives
    // ------------------------------------------------------------------
    colocatedVectorField djf_;
    colocatedVectorField fui_;
    colocatedScalarField fuiui_;
    colocatedVectorField djfuiui_;
    colocatedTensorField fuiuj_;
    colocatedTensorField uidjf_;
    colocatedTensorField djfui_;
    colocatedTensorField fdjui_;
    colocatedVectorField djfuiuj_;
    colocatedScalarField djfuiuiuj_;
    colocatedScalarField djfuiuiujalt_;

    // ------------------------------------------------------------------
    // Primary one-fluid Frederix pressure and viscous primitives
    // q = p/rho_mix, nu = mu_mix/rho_mix
    // ------------------------------------------------------------------
    colocatedScalarField q_;
    colocatedScalarField nu_;
    colocatedScalarField fQ_;
    colocatedVectorField djfQ_;
    colocatedVectorField fQui_;
    colocatedTensorField djfQui_;
    // Direct divergence d_j(f q u_j), preferred for pressure diffusion
    colocatedScalarField djfQuj_;

    colocatedTensorField fnuSij_;
    colocatedVectorField fnuSxj_;
    colocatedVectorField fnuSyj_;
    colocatedVectorField fnuSzj_;
    colocatedScalarField djfnuSxj_;
    colocatedScalarField djfnuSyj_;
    colocatedScalarField djfnuSzj_;
    colocatedScalarField uidjfnuSij_;
    colocatedScalarField fnuSijdjui_;

    // ------------------------------------------------------------------
    // Primary continuous-VOF Frederix interface primitives
    // Gamma_j,k = rho_mix d_j(f_k/rho_mix)
    // sigma_ij = -q delta_ij + 2 nu S_ij
    // ------------------------------------------------------------------
    colocatedScalarField gamma_;
    colocatedVectorField djG_;
    colocatedVectorField Gamma_;
    colocatedTensorField Sigma_;
    colocatedTensorField fSigma_;
    colocatedVectorField SigmaGamma_;
    colocatedScalarField uSigmaGamma_;

    // Pressure-only interface split.  These are not a competing interface
    // regularisation; they are the exact pressure part of the same Frederix
    // formulation and are useful for debugging pressure-gauge invariance.
    colocatedVectorField pressureSigmaGamma_;
    colocatedScalarField uPressureSigmaGamma_;
    colocatedScalarField fPressureStress_;

    // ------------------------------------------------------------------
    // Body-force / surface-tension covariance primitives
    // ------------------------------------------------------------------
    colocatedVectorField fsi_;
    colocatedScalarField fuisi_;
    colocatedVectorField fdrive_;
    colocatedScalarField fuidrive_;

    colocatedScalarField ff_;

    // ------------------------------------------------------------------
    // Retained phase-specific/Kataoka compatibility primitives.
    // These are NOT used by the primary Frederix budget.
    // ------------------------------------------------------------------
    colocatedTensorField Tij_;
    colocatedTensorField fTij_;
    colocatedVectorField rhoTijdjG_;
    colocatedScalarField rhoTijuidjG_;

public:

    TypeName("phaseBudgetPrimitives");

    phaseBudgetPrimitives
    (
        const budgetPrimitivesStaggeredTwoPhase& bpstp,
        const colocatedScalarField& f,
        const label phase
    );

    phaseBudgetPrimitives(const phaseBudgetPrimitives&) = delete;
    virtual ~phaseBudgetPrimitives();

    void correct();

    void operator=(const phaseBudgetPrimitives&) = delete;
};

}
}
}
}

#endif
