#ifndef functionObjects_PhaseKineticEnergy_H
#define functionObjects_PhaseKineticEnergy_H

#include "briscolaFunctionObject.H"
#include "fvMesh.H"

namespace Foam
{

namespace briscola
{

namespace fv
{

namespace functionObjects
{

// Time-history diagnostic for the Ilic bubble-train benchmark.
//
// alpha = 0 : phase 1, liquid
// alpha = 1 : phase 2, gas bubble
//
// The function object writes:
//   - phase volumes
//   - phase masses
//   - integral phase kinetic energies
//   - volume-averaged phase velocities
//   - translational KE based on the phase-mean velocity
//   - internal/fluctuating KE = integral KE - translational KE
//
// The phase-mean gas velocity, especially Ugas_x, is the most direct
// diagnostic of whether a terminal/steady bubble-rise velocity has been
// reached.
class PhaseKineticEnergy
:
    public briscolaFunctionObject
{
    const fvMesh& fvMsh_;

    scalar rho1_;
    scalar rho2_;
    label samplingSteps_;

    bool firstSample_;

    void sample();

public:

    TypeName("PhaseKineticEnergy");

    PhaseKineticEnergy
    (
        const word& name,
        const Time& runTime,
        const dictionary& dict
    );

    virtual bool read(const dictionary& dict);
    virtual bool execute();
    virtual bool write() { return true; }
    virtual bool end() { return true; }
};

}

}

}

}

#endif
