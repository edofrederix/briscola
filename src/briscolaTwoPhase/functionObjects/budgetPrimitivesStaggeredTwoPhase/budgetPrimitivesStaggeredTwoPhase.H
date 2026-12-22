#ifndef functionObjects_budgetPrimitivesStaggeredTwoPhase_H
#define functionObjects_budgetPrimitivesStaggeredTwoPhase_H

#include "briscolaFunctionObject.H"
#include "IOdictionary.H"
#include "meshFields.H"
#include "exSchemes.H"
#include "phaseBudgetPrimitives.H"
#include "twoPhaseModel.H"

namespace Foam
{
namespace briscola
{
namespace fv
{
namespace functionObjects
{

class budgetPrimitivesStaggeredTwoPhase
:
    public briscolaFunctionObject
{
    friend class phaseBudgetPrimitives;

    // Number of solver timesteps between primitive evaluations
    int samplingSteps_;

    // Reference to the Briscola finite-volume mesh
    const fvMesh& fvMsh_;

    // Two-phase model
    twoPhaseModel& tpm_;
    const staggeredScalarField& U_;
    colocatedScalarFaceField phi_;

    // Reconstructed colocated velocity and pressure solved by the flow solver
    const colocatedVectorField& Uc_;
    const colocatedScalarField& p_;

    // Phase indicators: phase 1 = 1-alpha, phase 2 = alpha
    colocatedScalarField f1_;
    const colocatedScalarField& f2_;

    // Constant pure-phase properties
    const scalar rho1_;
    const scalar rho2_;
    const scalar mu1_;
    const scalar mu2_;

    // Colocated mixture properties used by the primary budget
    colocatedScalarField rho_;
    colocatedScalarField mu_;

    // Solver-consistent colocated accelerations used in the TKE covariance
    // terms. The si field is surface-tension acceleration and drive field is
    // reduced gravity acceleration.
    colocatedVectorField si_;
    colocatedVectorField drive_;

    // Velocity gradient and strain-rate tensor
    colocatedTensorField djui_;
    colocatedTensorField Sij_;

    // Per-phase primitive sets
    phaseBudgetPrimitives bp1_;
    phaseBudgetPrimitives bp2_;

public:

    TypeName("budgetPrimitivesStaggeredTwoPhase");

    budgetPrimitivesStaggeredTwoPhase
    (
        const word& name,
        const Time& runTime,
        const dictionary& dict
    );

    virtual ~budgetPrimitivesStaggeredTwoPhase();

    virtual bool execute();
    virtual bool write();
    virtual bool end();

    void operator=(const budgetPrimitivesStaggeredTwoPhase&) = delete;
};

}
}
}
}

#endif
