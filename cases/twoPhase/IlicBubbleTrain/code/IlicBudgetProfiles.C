#include "IlicBudgetProfiles.H"
#include "addToRunTimeSelectionTable.H"
#include "meshFields.H"
#include "OFstream.H"
#include "OSspecific.H"
#include "Pstream.H"
#include "PstreamReduceOps.H"
#include "Time.H"

namespace Foam
{

namespace briscola
{

namespace fv
{

namespace functionObjects
{

defineTypeNameAndDebug(IlicBudgetProfiles, 0);

addToRunTimeSelectionTable
(
    functionObject,
    IlicBudgetProfiles,
    dictionary
);

IlicBudgetProfiles::IlicBudgetProfiles
(
    const word& name,
    const Time& runTime,
    const dictionary& dict
)
:
    briscolaFunctionObject(name, runTime, dict),
    fvMsh_(runTime.lookupObject<fvMesh>("briscolaMeshDict"))
{
    read(dict);
}

bool IlicBudgetProfiles::read(const dictionary&)
{
    return true;
}

void IlicBudgetProfiles::writePrimitiveRows() const
{
    const objectRegistry& db = fvMsh_.db();

    // Average of alpha is used to reconstruct <f_l> = 1 - <alpha>.
    const colocatedScalarField& alpha =
        db.lookupObject<colocatedScalarField>("alpha_avg");

    const colocatedVectorField& djf =
        db.lookupObject<colocatedVectorField>("djf1_avg");
    const colocatedVectorField& fui =
        db.lookupObject<colocatedVectorField>("fui1_avg");
    const colocatedVectorField& gasFui =
        db.lookupObject<colocatedVectorField>("fui2_avg");
    const colocatedTensorField& gasFuiuj =
        db.lookupObject<colocatedTensorField>("fuiuj2_avg");
    const colocatedScalarField& fuiui =
        db.lookupObject<colocatedScalarField>("fuiui1_avg");
    const colocatedVectorField& djfuiui =
        db.lookupObject<colocatedVectorField>("djfuiui1_avg");
    const colocatedTensorField& fuiuj =
        db.lookupObject<colocatedTensorField>("fuiuj1_avg");
    const colocatedTensorField& uidjf =
        db.lookupObject<colocatedTensorField>("uidjf1_avg");
    const colocatedTensorField& djfui =
        db.lookupObject<colocatedTensorField>("djfui1_avg");
    const colocatedTensorField& fdjui =
        db.lookupObject<colocatedTensorField>("fdjui1_avg");
    const colocatedVectorField& djfuiuj =
        db.lookupObject<colocatedVectorField>("djfuiuj1_avg");
    const colocatedScalarField& djfuiuiuj =
        db.lookupObject<colocatedScalarField>("djfuiuiuj1_avg");
    const colocatedScalarField& fQ =
        db.lookupObject<colocatedScalarField>("fQ1_avg");
    const colocatedVectorField& djfQ =
        db.lookupObject<colocatedVectorField>("djfQ1_avg");
    const colocatedScalarField& djfQuj =
        db.lookupObject<colocatedScalarField>("djfQuj1_avg");
    const colocatedScalarField& uidjfnuSij =
        db.lookupObject<colocatedScalarField>("uidjfnuSij1_avg");
    const colocatedScalarField& djfnuSxj =
        db.lookupObject<colocatedScalarField>("djfnuSxj1_avg");
    const colocatedScalarField& djfnuSyj =
        db.lookupObject<colocatedScalarField>("djfnuSyj1_avg");
    const colocatedScalarField& djfnuSzj =
        db.lookupObject<colocatedScalarField>("djfnuSzj1_avg");
    const colocatedTensorField& fnuSij =
        db.lookupObject<colocatedTensorField>("fnuSij1_avg");
    const colocatedScalarField& fnuSijdjui =
        db.lookupObject<colocatedScalarField>("fnuSijdjui1_avg");
    const colocatedTensorField& fSigma =
        db.lookupObject<colocatedTensorField>("fSigma1_avg");
    const colocatedVectorField& sigmaGamma =
        db.lookupObject<colocatedVectorField>("SigmaGamma1_avg");
    const colocatedScalarField& uSigmaGamma =
        db.lookupObject<colocatedScalarField>("uSigmaGamma1_avg");
    const colocatedVectorField& pressureSigmaGamma =
        db.lookupObject<colocatedVectorField>("pressureSigmaGamma1_avg");
    const colocatedScalarField& uPressureSigmaGamma =
        db.lookupObject<colocatedScalarField>("uPressureSigmaGamma1_avg");
    const colocatedScalarField& fPressureStress =
        db.lookupObject<colocatedScalarField>("fPressureStress1_avg");
    const colocatedVectorField& fdrive =
        db.lookupObject<colocatedVectorField>("fdrive1_avg");
    const colocatedScalarField& fuidrive =
        db.lookupObject<colocatedScalarField>("fuidrive1_avg");
    const colocatedVectorField& fsi =
        db.lookupObject<colocatedVectorField>("fsi1_avg");
    const colocatedScalarField& fuisi =
        db.lookupObject<colocatedScalarField>("fuisi1_avg");
    const colocatedScalarField& ff =
        db.lookupObject<colocatedScalarField>("ff1_avg");

    const colocatedVectorField& CC =
        fvMsh_.metrics<colocated>().cellCenters();

    const fileName outDir("postProcessing/IlicBudgetProfiles");
    mkDir(outDir);

    const fileName outFile
    (
        outDir
       /("liquid_primitives_rank_" + Foam::name(Pstream::myProcNo()) + ".csv")
    );

    OFstream os(outFile);
    os.precision(13);

    os  << "station,x,y,z,alpha_avg,djf_x,djf_y,djf_z,"
        << "fui_x,fui_y,fui_z,fuiui,djfuiui_x,djfuiui_y,djfuiui_z,"
        << "fuiuj_xx,fuiuj_xy,fuiuj_xz,fuiuj_yx,fuiuj_yy,fuiuj_yz,"
        << "fuiuj_zx,fuiuj_zy,fuiuj_zz,"
        << "uidjf_xx,uidjf_xy,uidjf_xz,uidjf_yx,uidjf_yy,uidjf_yz,"
        << "uidjf_zx,uidjf_zy,uidjf_zz,"
        << "djfui_xx,djfui_xy,djfui_xz,djfui_yx,djfui_yy,djfui_yz,"
        << "djfui_zx,djfui_zy,djfui_zz,"
        << "fdjui_xx,fdjui_xy,fdjui_xz,fdjui_yx,fdjui_yy,fdjui_yz,"
        << "fdjui_zx,fdjui_zy,fdjui_zz,"
        << "djfuiuj_x,djfuiuj_y,djfuiuj_z,djfuiuiuj,"
        << "fQ,djfQ_x,djfQ_y,djfQ_z,"
        << "djfQuj,"
        << "uidjfnuSij,djfnuSxj,djfnuSyj,djfnuSzj,"
        << "fnuSij_xx,fnuSij_xy,fnuSij_xz,fnuSij_yx,fnuSij_yy,fnuSij_yz,"
        << "fnuSij_zx,fnuSij_zy,fnuSij_zz,fnuSijdjui,"
        << "fSigma_xx,fSigma_xy,fSigma_xz,fSigma_yx,fSigma_yy,fSigma_yz,"
        << "fSigma_zx,fSigma_zy,fSigma_zz,"
        << "SigmaGamma_x,SigmaGamma_y,SigmaGamma_z,"
        << "uSigmaGamma,"
        << "pressureSigmaGamma_x,pressureSigmaGamma_y,pressureSigmaGamma_z,"
        << "uPressureSigmaGamma,"
        << "fPressureStress,"
        << "fdrive_x,fdrive_y,fdrive_z,"
        << "fuidrive,"
        << "fsi_x,fsi_y,fsi_z,fuisi,ff,"
        << "gas_fui_x,gas_fui_y,gas_fui_z,"
        << "gas_fuiuj_xx,gas_fuiuj_yy,gas_fuiuj_zz"
        << nl;

    const scalar stations[] = {31.5/64.0, 39.5/64.0};
    const scalar stationLabels[] = {0.492, 0.617};
    const scalar zTol = 1e-10;
    const tmp<colocatedScalarField> mask =
        fvMsh_.metrics<colocated>().fluidMask();

    // Find the closest fluid cell-centre planes on either side of each
    // benchmark station across all ranks. On the original 64^3 mesh the
    // two bounds coincide; other resolutions can require interpolation.
    for (label n = 0; n < 2; ++n)
    {
        const scalar target = stations[n];
        const scalar station = stationLabels[n];
        scalar lower = -GREAT;
        scalar upper = GREAT;

        forAllCells(alpha[0], d, i, j, k)
        {
            if (mask()(0,d,i,j,k) <= SMALL)
                continue;

            const scalar z = CC(0,d,i,j,k).z();
            if (z <= target + zTol)
                lower = Foam::max(lower, z);
            if (z >= target - zTol)
                upper = Foam::min(upper, z);
        }

        reduce(lower, maxOp<scalar>());
        reduce(upper, minOp<scalar>());

        if (lower == -GREAT || upper == GREAT)
        {
            FatalErrorInFunction
                << "No cell-centre planes bracket station " << target
                << exit(FatalError);
        }

        forAllCells(alpha[0], d, i, j, k)
        {
            if (mask()(0,d,i,j,k) <= SMALL)
                continue;

            const vector& c = CC(0,d,i,j,k);
            if (Foam::mag(c.z() - lower) > zTol
             && Foam::mag(c.z() - upper) > zTol)
                continue;

            const vector& a_djf = djf(0,d,i,j,k);
            const vector& a_fui = fui(0,d,i,j,k);
            const vector& a_djfuiui = djfuiui(0,d,i,j,k);
            const tensor& a_fuiuj = fuiuj(0,d,i,j,k);
            const tensor& a_uidjf = uidjf(0,d,i,j,k);
            const tensor& a_djfui = djfui(0,d,i,j,k);
            const tensor& a_fdjui = fdjui(0,d,i,j,k);
            const vector& a_djfuiuj = djfuiuj(0,d,i,j,k);
            const vector& a_djfQ = djfQ(0,d,i,j,k);
            const tensor& a_fnuSij = fnuSij(0,d,i,j,k);
            const tensor& a_fSigma = fSigma(0,d,i,j,k);
            const vector& a_sigmaGamma = sigmaGamma(0,d,i,j,k);
            const vector& a_pressureSigmaGamma =
                pressureSigmaGamma(0,d,i,j,k);
            const vector& a_fdrive = fdrive(0,d,i,j,k);
            const vector& a_fsi = fsi(0,d,i,j,k);

            const vector& gasU = gasFui(0,d,i,j,k);
            const tensor& gasUU = gasFuiuj(0,d,i,j,k);

            os  << station << ',' << c.x() << ',' << c.y() << ','
                << c.z() << ','
                << alpha(0,d,i,j,k) << ','
                << a_djf.x() << ',' << a_djf.y() << ',' << a_djf.z() << ','
                << a_fui.x() << ',' << a_fui.y() << ',' << a_fui.z() << ','
                << fuiui(0,d,i,j,k) << ','
                << a_djfuiui.x() << ',' << a_djfuiui.y() << ','
                << a_djfuiui.z() << ','
                << a_fuiuj.xx() << ',' << a_fuiuj.xy() << ','
                << a_fuiuj.xz() << ','
                << a_fuiuj.yx() << ',' << a_fuiuj.yy() << ','
                << a_fuiuj.yz() << ','
                << a_fuiuj.zx() << ',' << a_fuiuj.zy() << ','
                << a_fuiuj.zz() << ','
                << a_uidjf.xx() << ',' << a_uidjf.xy() << ','
                << a_uidjf.xz() << ','
                << a_uidjf.yx() << ',' << a_uidjf.yy() << ','
                << a_uidjf.yz() << ','
                << a_uidjf.zx() << ',' << a_uidjf.zy() << ','
                << a_uidjf.zz() << ','
                << a_djfui.xx() << ',' << a_djfui.xy() << ','
                << a_djfui.xz() << ','
                << a_djfui.yx() << ',' << a_djfui.yy() << ','
                << a_djfui.yz() << ','
                << a_djfui.zx() << ',' << a_djfui.zy() << ','
                << a_djfui.zz() << ','
                << a_fdjui.xx() << ',' << a_fdjui.xy() << ','
                << a_fdjui.xz() << ','
                << a_fdjui.yx() << ',' << a_fdjui.yy() << ','
                << a_fdjui.yz() << ','
                << a_fdjui.zx() << ',' << a_fdjui.zy() << ','
                << a_fdjui.zz() << ','
                << a_djfuiuj.x() << ',' << a_djfuiuj.y() << ','
                << a_djfuiuj.z() << ','
                << djfuiuiuj(0,d,i,j,k) << ','
                << fQ(0,d,i,j,k) << ','
                << a_djfQ.x() << ',' << a_djfQ.y() << ',' << a_djfQ.z() << ','
                << djfQuj(0,d,i,j,k) << ','
                << uidjfnuSij(0,d,i,j,k) << ','
                << djfnuSxj(0,d,i,j,k) << ','
                << djfnuSyj(0,d,i,j,k) << ','
                << djfnuSzj(0,d,i,j,k) << ','
                << a_fnuSij.xx() << ',' << a_fnuSij.xy() << ','
                << a_fnuSij.xz() << ','
                << a_fnuSij.yx() << ',' << a_fnuSij.yy() << ','
                << a_fnuSij.yz() << ','
                << a_fnuSij.zx() << ',' << a_fnuSij.zy() << ','
                << a_fnuSij.zz() << ','
                << fnuSijdjui(0,d,i,j,k) << ','
                << a_fSigma.xx() << ',' << a_fSigma.xy() << ','
                << a_fSigma.xz() << ','
                << a_fSigma.yx() << ',' << a_fSigma.yy() << ','
                << a_fSigma.yz() << ','
                << a_fSigma.zx() << ',' << a_fSigma.zy() << ','
                << a_fSigma.zz() << ','
                << a_sigmaGamma.x() << ',' << a_sigmaGamma.y() << ','
                << a_sigmaGamma.z() << ','
                << uSigmaGamma(0,d,i,j,k) << ','
                << a_pressureSigmaGamma.x() << ','
                << a_pressureSigmaGamma.y() << ','
                << a_pressureSigmaGamma.z() << ','
                << uPressureSigmaGamma(0,d,i,j,k) << ','
                << fPressureStress(0,d,i,j,k) << ','
                << a_fdrive.x() << ',' << a_fdrive.y() << ','
                << a_fdrive.z() << ','
                << fuidrive(0,d,i,j,k) << ','
                << a_fsi.x() << ',' << a_fsi.y() << ',' << a_fsi.z() << ','
                << fuisi(0,d,i,j,k) << ','
                << ff(0,d,i,j,k) << ','
                << gasU.x() << ',' << gasU.y() << ',' << gasU.z() << ','
                << gasUU.xx() << ',' << gasUU.yy() << ',' << gasUU.zz()
                << nl;
        }
    }

    Info<< "IlicBudgetProfiles: wrote local phase primitive rows to "
        << outFile << endl;
}

bool IlicBudgetProfiles::end()
{
    const dictionary& average =
        runTime_.controlDict().subDict("functions").subDict("timeAverage");
    const scalar start = Foam::max
    (
        average.lookupOrDefault<scalar>("startTime", 0.0),
        runTime_.startTime().value()
    );

    if (runTime_.value() > start)
        writePrimitiveRows();
    else
        Info<< "IlicBudgetProfiles: no averaging interval to export" << endl;

    return true;
}

}

}

}

}
