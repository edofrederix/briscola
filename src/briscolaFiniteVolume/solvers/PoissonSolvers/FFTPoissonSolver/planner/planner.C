#include "planner.H"

namespace Foam
{

namespace briscola
{

namespace fv
{

namespace FFT
{

// Constructor

planner::planner
(
    const fvMesh& fvMsh,
    const dictionary* plane
)
:
    I_(fvMsh.msh().decomp().map().shape()),
    N_(fvMsh.msh().cast<rectilinearMesh>().N()),
    interfaceIndex_(-1)
{
    // Identify initial decomposition type

    decompType_ = 0;

    if (I_.x() > 1 && I_.y() > 1 && I_.z() > 1)
    {
        decompType_ = 1;
    }
    else if (I_.x() == 1 && I_.y() > 1 && I_.z() > 1)
    {
        decompType_ = 2;
    }
    else if (I_.x() > 1 && I_.y() == 1 && I_.z() > 1)
    {
        decompType_ = 3;
    }
    else if (I_.x() > 1 && I_.y() > 1 && I_.z() == 1)
    {
        decompType_ = 4;
    }
    else if (I_.x() == 1 && I_.y() == 1 && I_.z() > 1)
    {
        decompType_ = 5;
    }
    else if (I_.x() == 1 && I_.y() > 1 && I_.z() == 1)
    {
        decompType_ = 6;
    }
    else if (I_.x() > 1 && I_.y() == 1 && I_.z() == 1)
    {
        decompType_ = 7;
    }

    // Select solve direction (for tridiagonal solver)

    const rectilinearMesh& mesh = fvMsh.msh().cast<rectilinearMesh>();

    solveDir_ = -1;

    if (!mesh.uniform().x() || !mesh.globalUniform().x())
    {
        solveDir_ = 0;
    }
    else if (!mesh.uniform().y() || !mesh.globalUniform().y())
    {
        solveDir_ = 1;
    }
    else if (!mesh.uniform().z() || !mesh.globalUniform().z())
    {
        solveDir_ = 2;
    }
    else
    {
        if
        (
            (
                   decompType_ == 0
                || decompType_ == 1
                || decompType_ == 3
                || decompType_ == 4
                || decompType_ == 7
            ) &&
            (
                N_.x() > 1
            )
        )
        {
            solveDir_ = 0;
        }
        else if
        (
            (
                   decompType_ == 2
                || decompType_ == 6
            ) &&
            (
                N_.y() > 1
            )
        )
        {
            solveDir_ = 1;
        }
        else
        {
            solveDir_ = 2;
        }
    }

    if (plane)
    {
        const dictionary& interface = *plane;
        vector normal(interface.lookup("normal"));
        const scalar position = readScalar(interface.lookup("position"));

        if (mag(normal) <= SMALL)
            FatalIOErrorInFunction(interface)
                << "Interface normal must be nonzero" << exit(FatalIOError);

        normal /= mag(normal);
        const vector localNormal = mesh.base() & normal;

        solveDir_ = -1;
        for (label d = 0; d < 3; d++)
            if (Foam::mag(Foam::mag(localNormal[d])-1.0) < 1e-10)
                solveDir_ = d;

        if (solveDir_ < 0)
            FatalIOErrorInFunction(interface)
                << "Interface must be aligned with a mesh direction"
                << exit(FatalIOError);

        for (label d = 0; d < 3; d++)
            if (d != solveDir_ && (!mesh.uniform()[d] || !mesh.globalUniform()[d]))
                FatalIOErrorInFunction(interface)
                    << "Transverse FFT directions must be uniform"
                    << exit(FatalIOError);

        const auto& points = mesh.globalPoints()[solveDir_];
        const scalar target = position*localNormal[solveDir_];
        const scalar tolerance = 1e-10*Foam::max
        (
            scalar(1), Foam::mag(points[N_[solveDir_]]-points[0])
        );

        for (label j = 1; j < N_[solveDir_]; j++)
            if (Foam::mag(points[j]-target) <= tolerance)
            {
                interfaceIndex_ = j;
                break;
            }

        if (!hasInterface())
            FatalIOErrorInFunction(interface)
                << "Interface position must coincide with an internal mesh face"
                << exit(FatalIOError);
    }

    // Select direction for first FFT

    firstTransDir_ = -1;

    switch (solveDir_)
    {
        case 0:
            if
            (
                   (decompType_ == 4 || decompType_ == 6)
                && (N_.z() > 1)
            )
            {
                firstTransDir_ = 2;
            }
            else
            {
                firstTransDir_ = 1;
            }
            break;

        case 1:
            if
            (
                   (decompType_ == 4 || decompType_ == 7)
                && (N_.z() > 1)
            )
            {
                firstTransDir_ = 2;
            }
            else
            {
                firstTransDir_ = 0;
            }
            break;

        case 2:
            if
            (
                   (decompType_ == 3 || decompType_ == 7)
                && (N_.y() > 1)
            )
            {
                firstTransDir_ = 1;
            }
            else
            {
                firstTransDir_ = 0;
            }
            break;

        default:
            FatalError
                << "Invalid solve direction."
                << endl;
            FatalError.exit();
            break;
    }
}

// Destructor

planner::~planner()
{}

}

}

}

}