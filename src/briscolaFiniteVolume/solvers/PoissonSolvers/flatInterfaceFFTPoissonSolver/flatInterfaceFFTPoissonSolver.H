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
    const label normalDir_;
    const label localSplit_;

    // Fixed coefficient for the application path. A generic solve with an
    // explicitly supplied coefficient still validates that coefficient.
    autoPtr<colocatedScalarFaceField> cachedMobility_;
    scalar lowerMobility_;
    scalar upperMobility_;

    void layerMobilities(const colocatedScalarFaceField&, scalar&, scalar&) const;

public:

    TypeName("flatInterfaceFFT");

    flatInterfaceFFTPoissonSolver(const dictionary&, const fvMesh&);

    using FFTPoissonSolver<stencil>::solve;

    // Prepare a frozen physical mobility (unmasked or already masked).
    // Call again if the coefficient changes.
    void initializeMobility(const colocatedScalarFaceField&);

    inline bool hasCachedMobility() const { return cachedMobility_.valid(); }

    void maskInterface(colocatedScalarFaceField&) const;

    // A supplied pressure mobility has zero conductance at the interface.
    // If omitted, use the explicitly initialized frozen coefficient.
    virtual void solve
    (
        colocatedScalarField&,
        const colocatedScalarField*,
        const colocatedScalarFaceField*,
        bool ddt = false,
        scalar dtFrac = 1
    );

    // Project the predicted volume flux using the initialized frozen
    // mobility, returning the corrected volume flux in the same field.
    void project
    (
        colocatedScalarField&,
        colocatedScalarFaceField&,
        scalar tau
    );
};

}
}
}
#endif
