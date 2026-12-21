#ifndef functionObjects_IlicBudgetProfiles_H
#define functionObjects_IlicBudgetProfiles_H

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

// Case-specific exporter for the Ilic et al. (2004) bubble-train benchmark.
// It writes the time-averaged phase-1 (liquid) budget primitives at the two
// benchmark stations for subsequent streamwise averaging.
class IlicBudgetProfiles
:
    public briscolaFunctionObject
{
    const fvMesh& fvMsh_;

    void writeLiquidPrimitiveRows() const;

public:

    TypeName("IlicBudgetProfiles");

    IlicBudgetProfiles
    (
        const word& name,
        const Time& runTime,
        const dictionary& dict
    );

    virtual bool read(const dictionary&);
    virtual bool execute() { return true; }
    virtual bool write() { return true; }
    virtual bool end();
};

}

}

}

}

#endif
