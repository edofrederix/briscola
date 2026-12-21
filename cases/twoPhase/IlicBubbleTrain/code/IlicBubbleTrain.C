#include "IlicBubbleTrain.H"
#include "addToRunTimeSelectionTable.H"
#include "meshFields.H"

namespace Foam
{

namespace briscola
{

namespace fv
{

namespace functionObjects
{

defineTypeNameAndDebug(IlicBubbleTrain, 0);

addToRunTimeSelectionTable
(
    functionObject,
    IlicBubbleTrain,
    dictionary
);

bool IlicBubbleTrain::read(const dictionary& dict)
{
    if (runTime_.time().value() == 0.0)
    {
        colocatedScalarField& alpha =
            runTime_.lookupObjectRef<colocatedScalarField>("alpha");

        alpha = Zero;

        const colocatedVertexVectorField& verts =
            alpha.fvMsh().metrics<colocated>().vertexCenters();

        const scalar Db = 0.25;
        const scalar radius = 0.5*Db;
        const vector centre(0.5, 0.5, 0.5);

        // A 4^3 sub-cell indicator integration gives a much closer initial
        // spherical volume than a simple 8-vertex cell initializer.
        // It only runs once at t = 0.
        const label nSub = 4;
        const scalar invN = 1.0/scalar(nSub);
        const scalar invSamples = 1.0/scalar(nSub*nSub*nSub);

        forAllCells(alpha, i, j, k)
        {
            scalar xmin = verts(i,j,k)[0].x();
            scalar xmax = xmin;
            scalar ymin = verts(i,j,k)[0].y();
            scalar ymax = ymin;
            scalar zmin = verts(i,j,k)[0].z();
            scalar zmax = zmin;

            for (label vi = 1; vi < 8; vi++)
            {
                const vector& q = verts(i,j,k)[vi];

                xmin = Foam::min(xmin, q.x());
                xmax = Foam::max(xmax, q.x());
                ymin = Foam::min(ymin, q.y());
                ymax = Foam::max(ymax, q.y());
                zmin = Foam::min(zmin, q.z());
                zmax = Foam::max(zmax, q.z());
            }

            label inside = 0;

            for (label ii = 0; ii < nSub; ii++)
            for (label jj = 0; jj < nSub; jj++)
            for (label kk = 0; kk < nSub; kk++)
            {
                const vector q
                (
                    xmin + (scalar(ii) + 0.5)*invN*(xmax - xmin),
                    ymin + (scalar(jj) + 0.5)*invN*(ymax - ymin),
                    zmin + (scalar(kk) + 0.5)*invN*(zmax - zmin)
                );

                if (Foam::mag(q - centre) <= radius)
                {
                    inside++;
                }
            }

            alpha(i,j,k) = scalar(inside)*invSamples;
        }

        alpha.correctBoundaryConditions();

        // Staggered velocity field. This follows the initialization pattern
        // used by the feature/twoPhaseBudgets stratifiedFlow reference case.
        // The Ilic benchmark starts from rest.
        staggeredScalarField& U =
            runTime_.lookupObjectRef<staggeredScalarField>("U");

        U = Zero;
        U.correctBoundaryConditions();

        const colocatedScalarDirection& cv =
            alpha.fvMsh().metrics<colocated>().cellVolumes()[0][0];

        const tmp<colocatedScalarField> tMask =
            alpha.fvMsh().metrics<colocated>().fluidMask();

        const colocatedScalarDirection& mask = tMask()[0][0];
        const colocatedScalarDirection& a = alpha[0][0];

        const scalar V = gSum(mask*cv);
        const scalar Vg = gSum(mask*a*cv);

        // Exact volume of a sphere with diameter Db.
        // Written explicitly instead of pow(Db,3) because this source file
        // lives in Foam::briscola::fv, where Briscola defines mesh-field
        // overloads of pow().
        const scalar VgExact =
            constant::mathematical::pi/6.0*Db*Db*Db;

        Info<< "IlicBubbleTrain initialized" << nl
            << "  gas volume = " << Vg << nl
            << "  gas volume fraction = " << Vg/V << nl
            << "  exact sphere volume = " << VgExact << nl
            << "  relative geometry error = "
            << Foam::mag(Vg - VgExact)/VgExact << nl
            << "  Db = " << Db
            << ", Eo(Db) = 3.065625"
            << ", Mo = 3.065625e-6"
            << endl;
    }

    return true;
}

}

}

}

}
