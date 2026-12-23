#ifndef functionObjects_IlicBubbleTrain_H
#define functionObjects_IlicBubbleTrain_H

#include "briscolaFunctionObject.H"

namespace Foam
{

namespace briscola
{

namespace fv
{

namespace functionObjects
{

class IlicBubbleTrain
:
    public briscolaFunctionObject
{
public:

    TypeName("IlicBubbleTrain");

    IlicBubbleTrain
    (
        const word& name,
        const Time& runTime,
        const dictionary& dict
    )
    :
        briscolaFunctionObject(name, runTime, dict)
    {
        read(dict);
    }

    virtual bool read(const dictionary&);

    virtual bool execute() { return true; }

    virtual bool write() { return true; }

    virtual bool end() { return true; }
};

}

}

}

}

#endif
