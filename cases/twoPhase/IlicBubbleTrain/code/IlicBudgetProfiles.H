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
// It writes liquid budget primitives and gas velocity moments on the
// cell-centre planes bracketing the two benchmark stations.
class IlicBudgetProfiles
:
    public briscolaFunctionObject
{
    const fvMesh& fvMsh_;

    void writePrimitiveRows() const;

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
