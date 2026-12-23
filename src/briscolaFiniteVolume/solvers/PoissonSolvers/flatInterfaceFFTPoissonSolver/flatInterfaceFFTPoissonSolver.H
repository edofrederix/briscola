#ifndef flatInterfaceFFTPoissonSolver_H
#define flatInterfaceFFTPoissonSolver_H

#include "FFTPoissonSolver.H"

namespace Foam
{
namespace briscola
{
namespace fv
{

// Direct pressure projection for a frozen, face-aligned two-layer interface.
class flatInterfaceFFTPoissonSolver
:
    public FFTPoissonSolver<stencil>
{
    void layerMobilities(const colocatedScalarFaceField&, scalar&, scalar&) const;

public:

    TypeName("flatInterfaceFFT");

    flatInterfaceFFTPoissonSolver(const dictionary&, const fvMesh&);

    using FFTPoissonSolver<stencil>::solve;

    void maskInterface(colocatedScalarFaceField&) const;

    // The supplied pressure mobility has zero conductance at the interface.
    virtual void solve
    (
        colocatedScalarField&,
        const colocatedScalarField*,
        const colocatedScalarFaceField*,
        bool ddt = false,
        scalar dtFrac = 1
    );

    // Mask the predicted volume flux and physical mobility, then return the
    // corrected volume flux in the same field.
    void project
    (
        colocatedScalarField&,
        colocatedScalarFaceField&,
        const colocatedScalarFaceField&,
        scalar tau
    );
};

}
}
}
#endif
