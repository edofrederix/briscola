#ifndef geometricGrading_H
#define geometricGrading_H

#include "grading.H"
#include "vector.H"
#include "tensor.H"

namespace Foam
{

namespace briscola
{

namespace gradings
{

class geometricGrading
:
    public grading
{
    // Grading factors
    vector f_;

    // Disallow default bitwise assignment
    void operator=(const geometricGrading&);

public:

    // Runtime type information
    TypeName("geometric");

    // Construct from components
    geometricGrading(const brick& b);

    // Copy constructor
    geometricGrading(const geometricGrading&);

    // Copy with a different owning brick.
    geometricGrading(const geometricGrading& g, const brick& b)
    :
        grading(b),
        f_(g.f_)
    {}

    // Clone grading
    virtual autoPtr<grading> clone() const
    {
        return autoPtr<grading>(new geometricGrading(*this));
    }

    virtual autoPtr<grading> clone(const brick& b) const
    {
        return autoPtr<grading>(new geometricGrading(*this, b));
    }

    // Linear normalized mapping function
    virtual tmp<scalarField> operator()
    (
        const scalarField& f,
        const label e
    ) const;

    // Transform the grading given a transformation tensor
    virtual void transform(const labelTensor T)
    {
        f_ = tensor(T) & f_;

        for (label cmpt = 0; cmpt < 3; cmpt++)
            if (f_[cmpt] < 0)
                f_[cmpt] = -1.0/f_[cmpt];
    }
};

}

}

}

#endif
