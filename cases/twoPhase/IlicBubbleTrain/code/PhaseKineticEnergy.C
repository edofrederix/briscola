#include "PhaseKineticEnergy.H"
#include "addToRunTimeSelectionTable.H"
#include "meshFields.H"
#include "OSspecific.H"
#include "Pstream.H"
#include "PstreamReduceOps.H"
#include "twoPhaseModel.H"
#include "Time.H"
#include <fstream>
#include <cmath>
#include <iomanip>
#include <limits>

namespace Foam
{

namespace briscola
{

namespace fv
{

namespace functionObjects
{

defineTypeNameAndDebug(PhaseKineticEnergy, 0);

addToRunTimeSelectionTable
(
    functionObject,
    PhaseKineticEnergy,
    dictionary
);

PhaseKineticEnergy::PhaseKineticEnergy
(
    const word& name,
    const Time& runTime,
    const dictionary& dict
)
:
    briscolaFunctionObject(name, runTime, dict),
    fvMsh_(runTime.lookupObject<fvMesh>("briscolaMeshDict")),
    rho1_(1.0),
    rho2_(1.0),
    samplingSteps_(1),
    firstSample_(true)
{
    read(dict);
}

bool PhaseKineticEnergy::read(const dictionary& dict)
{
    samplingSteps_ = dict.lookupOrDefault<label>("samplingSteps", 1);

    if (samplingSteps_ < 1)
        FatalIOErrorInFunction(dict)
            << "samplingSteps must be at least one" << exit(FatalIOError);

    // Read the phase densities from the same registered two-phase model used
    // by the solver.  Its dictionary contains the case rho1/rho2 entries.
    const twoPhaseModel& tpm =
        fvMsh_.db().lookupObject<twoPhaseModel>("briscolaTwoPhaseDict");

    rho1_ = tpm.dict().lookup<scalar>("rho1");
    rho2_ = tpm.dict().lookup<scalar>("rho2");

    return true;
}

void PhaseKineticEnergy::sample()
{
    const objectRegistry& db = fvMsh_.db();

    const colocatedScalarField& alpha =
        db.lookupObject<colocatedScalarField>("alpha");

    // Uc is the cell-centred velocity reconstructed by
    // briscolaStaggeredTwoPhase. Using Uc makes the volume integrals
    // unambiguous and is consistent with the staggered two-phase budget
    // implementation in this branch.
    const colocatedVectorField& Uc =
        db.lookupObject<colocatedVectorField>("Uc");

    const colocatedScalarDirection& cv =
        fvMsh_.metrics<colocated>().cellVolumes()[0][0];

    const tmp<colocatedScalarField> tMask =
        fvMsh_.metrics<colocated>().fluidMask();

    const colocatedScalarDirection& mask = tMask()[0][0];

    // The benchmark is a unit cube, periodic along x and z. Circular
    // moments follow a bubble across either periodic boundary.
    const colocatedVectorField& centres =
        fvMsh_.metrics<colocated>().cellCenters();
    const scalar twoPi = 2*std::acos(-1.0);
    vector sinMoment = Zero, cosMoment = Zero;
    scalar yMoment = 0.0;

    scalar V1 = 0.0;
    scalar V2 = 0.0;
    scalar KE1 = 0.0;
    scalar KE2 = 0.0;

    vector intU1 = Zero;
    vector intU2 = Zero;

    forAllCells(alpha[0], d, i, j, k)
    {
        const scalar fluid = mask(i,j,k);

        if (fluid <= SMALL)
        {
            continue;
        }

        const scalar dV = fluid*cv(i,j,k);
        const scalar a2 = Foam::max(0.0, Foam::min(1.0, alpha(0,d,i,j,k)));
        const scalar a1 = 1.0 - a2;
        const vector& u = Uc(0,d,i,j,k);
        const scalar u2 = magSqr(u);

        V1 += a1*dV;
        V2 += a2*dV;

        if (a2 > 0)
        {
            const vector& x = centres(0,d,i,j,k);
            const scalar gasVolume = a2*dV;
            sinMoment.x() += gasVolume*std::sin(twoPi*x.x());
            cosMoment.x() += gasVolume*std::cos(twoPi*x.x());
            sinMoment.z() += gasVolume*std::sin(twoPi*x.z());
            cosMoment.z() += gasVolume*std::cos(twoPi*x.z());
            yMoment += gasVolume*x.y();
        }

        intU1 += a1*u*dV;
        intU2 += a2*u*dV;

        KE1 += 0.5*rho1_*a1*u2*dV;
        KE2 += 0.5*rho2_*a2*u2*dV;
    }

    // Global MPI sums.
    reduce(V1, sumOp<scalar>());
    reduce(V2, sumOp<scalar>());
    reduce(sinMoment, sumOp<vector>());
    reduce(cosMoment, sumOp<vector>());
    reduce(yMoment, sumOp<scalar>());
    reduce(KE1, sumOp<scalar>());
    reduce(KE2, sumOp<scalar>());
    reduce(intU1, sumOp<vector>());
    reduce(intU2, sumOp<vector>());

    const scalar M1 = rho1_*V1;
    const scalar M2 = rho2_*V2;

    const vector U1 = V1 > VSMALL ? intU1/V1 : vector::zero;
    const vector U2 = V2 > VSMALL ? intU2/V2 : vector::zero;

    // Decompose the total phase KE into bulk translation plus
    // internal/fluctuating motion.  This is useful for distinguishing terminal
    // rise from changing internal circulation/deformation.
    const scalar KE1trans = 0.5*M1*magSqr(U1);
    const scalar KE2trans = 0.5*M2*magSqr(U2);

    const scalar KE1internal = KE1 - KE1trans;
    const scalar KE2internal = KE2 - KE2trans;

    if (Pstream::master())
    {
        const scalar undefined = std::numeric_limits<scalar>::quiet_NaN();
        const auto periodicCentre = [=](scalar sine, scalar cosine)
        {
            if (V2 <= VSMALL || std::hypot(sine, cosine) <= SMALL*V2)
                return undefined;

            const scalar centre = std::atan2(sine, cosine)/twoPi;
            const scalar wrapped = centre < 0 ? centre + 1 : centre;
            return wrapped >= 1 ? scalar(0) : wrapped;
        };

        const fileName outDir("postProcessing/phaseKineticEnergy");
        mkDir(outDir);

        const fileName outFile(outDir/"phaseKineticEnergy.dat");
        const bool freshRun = firstSample_ && runTime_.startTime().value() == 0;
        const bool newFile = freshRun || !isFile(outFile);

        std::ofstream os
        (
            outFile.c_str(),
            std::ios_base::out
          | (freshRun ? std::ios_base::trunc : std::ios_base::app)
        );

        if (!os.good())
        {
            FatalErrorInFunction
                << "Cannot open " << outFile << " for appending"
                << exit(FatalError);
        }

        if (newFile || firstSample_)
        {
            os  << "# t "
                << "V_liquid V_gas "
                << "M_liquid M_gas "
                << "KE_liquid KE_gas KE_total "
                << "Uliq_x Uliq_y Uliq_z "
                << "Ugas_x Ugas_y Ugas_z "
                << "KEtrans_liquid KEtrans_gas "
                << "KEinternal_liquid KEinternal_gas xg yg zg\n";
        }

        os  << std::setprecision(13) << runTime_.time().value() << ' '
            << V1 << ' ' << V2 << ' '
            << M1 << ' ' << M2 << ' '
            << KE1 << ' ' << KE2 << ' ' << KE1 + KE2 << ' '
            << U1.x() << ' ' << U1.y() << ' ' << U1.z() << ' '
            << U2.x() << ' ' << U2.y() << ' ' << U2.z() << ' '
            << KE1trans << ' ' << KE2trans << ' '
            << KE1internal << ' ' << KE2internal << ' '
            << periodicCentre(sinMoment.x(), cosMoment.x()) << ' '
            << (V2 > VSMALL ? yMoment/V2 : undefined) << ' '
            << periodicCentre(sinMoment.z(), cosMoment.z())
            << '\n';
    }

    firstSample_ = false;
}

bool PhaseKineticEnergy::execute()
{
    if (runTime_.timeIndex() % samplingSteps_ == 0)
    {
        sample();
    }

    return true;
}

}

}

}

}
