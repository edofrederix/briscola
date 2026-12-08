#include "phaseBudgetPrimitives.H"
#include "budgetPrimitivesStaggeredTwoPhase.H"

namespace Foam
{
namespace briscola
{
namespace fv
{
namespace functionObjects
{

defineTypeNameAndDebug(phaseBudgetPrimitives, 0);

phaseBudgetPrimitives::phaseBudgetPrimitives
(
    const budgetPrimitivesStaggeredTwoPhase& bp,
    const colocatedScalarField& f,
    const label phase
)
:
    bp_(bp),
    fvMsh_(bp_.fvMsh_),
    rhoPhase_(bp_.tpm_.dict().lookup<scalar>("rho"+Foam::name(phase))),
    muPhase_(bp_.tpm_.dict().lookup<scalar>("mu"+Foam::name(phase))),
    f_(f),
    Uc_(bp_.Uc_),
    p_(bp_.p_),
    rhoMix_(bp_.rho_),
    muMix_(bp_.mu_),
    si_(bp_.si_),
    drive_(bp_.drive_),
    Sij_(bp_.Sij_),
    djui_(bp_.djui_),

    djf_
    (
        "djf"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    fui_
    (
        "fui"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    fuiui_
    (
        "fuiui"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    djfuiui_
    (
        "djfuiui"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    fuiuj_
    (
        "fuiuj"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    uidjf_
    (
        "uidjf"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    djfui_
    (
        "djfui"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    fdjui_
    (
        "fdjui"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    djfuiuj_
    (
        "djfuiuj"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    djfuiuiuj_
    (
        "djfuiuiuj"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    djfuiuiujalt_
    (
        "djfuiuiuj_alt"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),

    q_
    (
        "qFrederix"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    nu_
    (
        "nuFrederix"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    fQ_
    (
        "fQ"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    djfQ_
    (
        "djfQ"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    fQui_
    (
        "fQui"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::NO_WRITE, true
    ),
    djfQui_
    (
        "djfQui"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    djfQuj_
    (
        "djfQuj"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),

    fnuSij_
    (
        "fnuSij"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    fnuSxj_
    (
        "fnuSxj"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::NO_WRITE, true
    ),
    fnuSyj_
    (
        "fnuSyj"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::NO_WRITE, true
    ),
    fnuSzj_
    (
        "fnuSzj"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::NO_WRITE, true
    ),
    djfnuSxj_
    (
        "djfnuSxj"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    djfnuSyj_
    (
        "djfnuSyj"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    djfnuSzj_
    (
        "djfnuSzj"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    uidjfnuSij_
    (
        "uidjfnuSij"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    fnuSijdjui_
    (
        "fnuSijdjui"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),

    gamma_
    (
        "gammaFrederix"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    djG_
    (
        "djGammaFrederix"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    Gamma_
    (
        "GammaFrederix"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    Sigma_
    (
        "SigmaFrederix"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    fSigma_
    (
        "frederixFSigma"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    SigmaGamma_
    (
        "frederixSigmaGamma"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    uSigmaGamma_
    (
        "frederixUSigmaGamma"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    pressureSigmaGamma_
    (
        "frederixPressureSigmaGamma"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    uPressureSigmaGamma_
    (
        "frederixUPressureSigmaGamma"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    fPressureStress_
    (
        "frederixFPressureStress"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),

    fsi_
    (
        "fsi"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    fuisi_
    (
        "fuisi"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    fdrive_
    (
        "fdrive"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    fuidrive_
    (
        "fuidrive"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    ff_
    (
        "ff"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),

    Tij_
    (
        "TijKataoka"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::NO_WRITE, true
    ),
    fTij_
    (
        "fTij"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    rhoTijdjG_
    (
        "rhoTijdjG"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    ),
    rhoTijuidjG_
    (
        "rhoTijuidjG"+Foam::name(phase), fvMsh_,
        IOobject::NO_READ, IOobject::AUTO_WRITE, true
    )
{
    djf_ = Zero;
    fui_ = Zero;
    fuiui_ = Zero;
    djfuiui_ = Zero;
    fuiuj_ = Zero;
    uidjf_ = Zero;
    djfui_ = Zero;
    fdjui_ = Zero;
    djfuiuj_ = Zero;
    djfuiuiuj_ = Zero;
    djfuiuiujalt_ = Zero;

    q_ = Zero;
    nu_ = Zero;
    fQ_ = Zero;
    djfQ_ = Zero;
    fQui_ = Zero;
    djfQui_ = Zero;
    djfQuj_ = Zero;

    fnuSij_ = Zero;
    fnuSxj_ = Zero;
    fnuSyj_ = Zero;
    fnuSzj_ = Zero;
    djfnuSxj_ = Zero;
    djfnuSyj_ = Zero;
    djfnuSzj_ = Zero;
    uidjfnuSij_ = Zero;
    fnuSijdjui_ = Zero;

    gamma_ = Zero;
    djG_ = Zero;
    Gamma_ = Zero;
    Sigma_ = Zero;
    fSigma_ = Zero;
    SigmaGamma_ = Zero;
    uSigmaGamma_ = Zero;
    pressureSigmaGamma_ = Zero;
    uPressureSigmaGamma_ = Zero;
    fPressureStress_ = Zero;

    fsi_ = Zero;
    fuisi_ = Zero;
    fdrive_ = Zero;
    fuidrive_ = Zero;
    ff_ = Zero;

    Tij_ = Zero;
    fTij_ = Zero;
    rhoTijdjG_ = Zero;
    rhoTijuidjG_ = Zero;
}

phaseBudgetPrimitives::~phaseBudgetPrimitives()
{}

void phaseBudgetPrimitives::correct()
{
    // ------------------------------------------------------------------
    // Basic kinematic primitives
    // ------------------------------------------------------------------
    djf_ = ex::grad(f_);
    djf_.correctBoundaryConditions();

    fui_ = f_*Uc_;
    fui_.correctBoundaryConditions();

    fuiui_ = f_*(Uc_ & Uc_);
    fuiui_.correctBoundaryConditions();
    djfuiui_ = ex::grad(fuiui_);

    fuiuj_ = f_*Uc_*Uc_;
    fuiuj_.correctBoundaryConditions();

    uidjf_ = Uc_*djf_;
    fdjui_ = f_*djui_;

    // IMPORTANT: use the same product-rule decomposition as the Basilisk
    // post-processing, rather than a separate discrete grad(f*u).  This
    // prevents a discrete Leibniz-rule mismatch from contaminating production
    // and transport when comparing the two codes.
    djfui_ = uidjf_ + fdjui_;

    // Transport the cell moments using the solver's normal volume flux.
    djfuiuj_ = ex::div(ex::interp(fui_)*bp_.phi_);

    // Divergence of f |u|^2 u_j.
    djfuiuiuj_ = ex::div(ex::interp(fuiui_)*bp_.phi_);

    // Correct analytical product-rule diagnostic.  The old implementation
    // used u_x^3 f_x + u_y^3 f_y + u_z^3 f_z and omitted the cross terms.
    forAllCells(djfuiuiujalt_, i, j, k)
    {
        const vector& U = Uc_(i,j,k);
        const vector& gradF = djf_(i,j,k);
        const tensor& gradU = djui_(i,j,k);

        const scalar magSqrU = U & U;
        const scalar divU = gradU.xx() + gradU.yy() + gradU.zz();

        const scalar uiujDjui =
              U.x()*U.x()*gradU.xx()
            + U.x()*U.y()*gradU.xy()
            + U.x()*U.z()*gradU.xz()
            + U.y()*U.x()*gradU.yx()
            + U.y()*U.y()*gradU.yy()
            + U.y()*U.z()*gradU.yz()
            + U.z()*U.x()*gradU.zx()
            + U.z()*U.y()*gradU.zy()
            + U.z()*U.z()*gradU.zz();

        djfuiuiujalt_(i,j,k) =
              f_(i,j,k)*magSqrU*divU
            + 2.0*f_(i,j,k)*uiujDjui
            + magSqrU*(U & gradF);
    }

    // ------------------------------------------------------------------
    // Primary one-fluid Frederix pressure/viscous variables
    // ------------------------------------------------------------------
    // No hydrostatic g.x term is added here.  Briscola already applies the
    // mean-density-reduced gravity explicitly in the momentum equation, and
    // p is the periodic pressure variable to be used by the budget.
    forAllCells(q_, i, j, k)
    {
        const scalar rhoMix = rhoMix_(i,j,k);
        q_(i,j,k) = p_(i,j,k)/rhoMix;
        nu_(i,j,k) = muMix_(i,j,k)/rhoMix;
    }
    q_.correctBoundaryConditions();
    nu_.correctBoundaryConditions();

    fQ_ = f_*q_;
    fQ_.correctBoundaryConditions();
    djfQ_ = ex::grad(fQ_);

    fQui_ = fQ_*Uc_;
    fQui_.correctBoundaryConditions();
    djfQui_ = ex::grad(fQui_);
    djfQuj_ = ex::div(ex::interp(fQ_)*bp_.phi_);

    fnuSij_ = f_*nu_*Sij_;
    fnuSij_.correctBoundaryConditions();

    fnuSxj_ = (T(fnuSij_) & vector(1,0,0));
    fnuSyj_ = (T(fnuSij_) & vector(0,1,0));
    fnuSzj_ = (T(fnuSij_) & vector(0,0,1));
    fnuSxj_.correctBoundaryConditions();
    fnuSyj_.correctBoundaryConditions();
    fnuSzj_.correctBoundaryConditions();

    // Replace the interpolated normal derivative with the face derivative.
    // Keep the interpolated tangential derivatives in the face strain.
    const auto& metrics = fvMsh_.metrics<colocated>();
    const colocatedVectorFaceField normalGrad(ex::faceGrad(Uc_));
    const colocatedScalarFaceField fraction(ex::interp(f_));
    const colocatedScalarFaceField viscosity(ex::interp(nu_));
    colocatedVectorFaceField stressFlux("phaseViscousFlux", fvMsh_);
    forAllFaces(stressFlux, d, i, j, k)
    {
        const labelVector cell(i,j,k);
        const labelVector nei(lowerNeighbor(cell,d));
        const vector& n = metrics.faceNormals()[d](cell);
        const tensor grad =
            djui_(i,j,k)*metrics.faceWeightsCenter()[d](cell)
          + djui_(nei.x(),nei.y(),nei.z())
           *metrics.faceWeightsNeighbor()[d](cell);
        const vector correction = normalGrad[d](cell) - (grad & n);
        const tensor faceGrad = grad + correction*n;
        stressFlux[d](cell) =
            0.5*fraction[d](cell)*viscosity[d](cell)
           *metrics.faceAreas()[d](cell)*((faceGrad + faceGrad.T()) & n);
    }
    const colocatedVectorField stressDiv(ex::div(stressFlux));
    djfnuSxj_ = stressDiv.component(vector::X);
    djfnuSyj_ = stressDiv.component(vector::Y);
    djfnuSzj_ = stressDiv.component(vector::Z);

    fnuSijdjui_ = (fnuSij_ && djui_);

    uidjfnuSij_ =
          Uc_.component(vector::X)*djfnuSxj_
        + Uc_.component(vector::Y)*djfnuSyj_
        + Uc_.component(vector::Z)*djfnuSzj_;

    // ------------------------------------------------------------------
    // Primary continuous-VOF Frederix interface variables
    // ------------------------------------------------------------------
    // Gamma_j,k = rho_mix d_j(f_k/rho_mix)
    forAllCells(gamma_, i, j, k)
        gamma_(i,j,k) = f_(i,j,k)/rhoMix_(i,j,k);

    gamma_.correctBoundaryConditions();
    djG_ = ex::grad(gamma_);

    forAllCells(Gamma_, i, j, k)
        Gamma_(i,j,k) = rhoMix_(i,j,k)*djG_(i,j,k);

    // sigma_ij = -q delta_ij + 2 nu S_ij
    forAllCells(Sigma_, i, j, k)
    {
        Sigma_(i,j,k) =
            2.0*nu_(i,j,k)*Sij_(i,j,k)
          - tensor::I*q_(i,j,k);
    }

    fSigma_ = f_*Sigma_;
    SigmaGamma_ = Sigma_ & Gamma_;
    uSigmaGamma_ = Uc_ & SigmaGamma_;

    // Exact pressure split of the SAME Frederix interface formulation.
    pressureSigmaGamma_ = -q_*Gamma_;
    uPressureSigmaGamma_ = Uc_ & pressureSigmaGamma_;
    fPressureStress_ = -f_*q_;

    // ------------------------------------------------------------------
    // Surface-tension and reduced-gravity work primitives
    // ------------------------------------------------------------------
    // si_ and drive_ are accelerations.  The phase weighting must be present
    // in BOTH members of each covariance.
    fsi_ = f_*si_;
    fuisi_ = f_*(Uc_ & si_);

    fdrive_ = f_*drive_;
    fuidrive_ = f_*(Uc_ & drive_);

    ff_ = f_*f_;

    // ------------------------------------------------------------------
    // Retained phase-specific/Kataoka compatibility block
    // ------------------------------------------------------------------
    // This is deliberately separated from the primary Frederix variables.
    // No g.x hydrostatic term is inserted into Q_k or T_ij.
    const scalar nuPhase = muPhase_/rhoPhase_;

    forAllCells(Tij_, i, j, k)
    {
        Tij_(i,j,k) =
            2.0*nuPhase*Sij_(i,j,k)
          - tensor::I*(p_(i,j,k)/rhoPhase_);
    }

    fTij_ = f_*Tij_;

    // Historical field names are kept for compatibility, but these now mean
    // T_ij^(k) d_j f_k and u_i T_ij^(k) d_j f_k directly.
    rhoTijdjG_ = Tij_ & djf_;
    rhoTijuidjG_ = Tij_ && (Uc_*djf_);
}

}
}
}
}
