// The FOAM Project // File: lateralValves.H
/*
-------------------------------------------------------------------------------
 =========         | Class Interface
 \\      /         |
  \\    /          | Name:   lateralValves
   \\  /           | Family: engine
    \\/            |
    F ield         | FOAM version: 2.3
    O peration     |
    A and          | Copyright (C) 1991-2004 Nabla Ltd.
    M anipulation  |          All Rights Reserved.
-------------------------------------------------------------------------------
CLASS
    WiebeQ

DESCRIPTION

AUTHOR


*/
// ------------------------------------------------------------------------- //

#include "WiebeQ.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{

defineTypeNameAndDebug(WiebeQ, 0);
addToRunTimeSelectionTable(heatRelease, WiebeQ, dictionary);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

WiebeQ::WiebeQ
(
    const dictionary& dict,
    const psiReactionThermo& ct,
    const engineTime& engineDB,
    const scalar& stoichiometricMixtureFraction
)
:
    heatRelease(dict, ct, engineDB, stoichiometricMixtureFraction),
    coeffsDict_(dict.subDict("freePiston").subDict(typeName + "Data")),
    cellZoneName_(coeffsDict_.lookup("cellZoneName")),
    dtComb_(readScalar(coeffsDict_.lookup("dtComb"))),
    a_(readScalar(coeffsDict_.lookup("a"))),
    m_(readScalar(coeffsDict_.lookup("m"))),
    AFRatio_(readScalar(coeffsDict_.lookup("AFRatio"))),
    fuelHi_(readScalar(coeffsDict_.lookup("fuelHi"))),
    combEff_(readScalar(coeffsDict_.lookup("combEff"))),
    tStart_(GREAT),
    pathFileName_(engineDB.path()),
    WiebeSummary_(pathFileName_/"Wiebe.sum")

{
    Info << "constructing WiebeQ" << endl;
}

// * * * * * * * * * * * * * * * * Destructors  * * * * * * * * * * * * * * //

WiebeQ::~WiebeQ()
{}

// * * * * * * * * * * * * *  Member Functions  * * * * * * * * * * * //


void WiebeQ::update(const PtrList<gasHThermoPhysics>& thermoData)
{

    forAll(qComb_, celli)
    {
        qComb_[celli] = 0.0;
    }


    const scalar t = mesh_.time().value();

    const scalar dt = mesh_.time().deltaTValue();

    const scalar ts = tStart_;
    const scalar te = tStart_ + dtComb_;


    if(t > ts)
    {

        Info << "t = " << t << ", ts = " << ts << ", te = " << te << endl;

        scalar dxbdt = a_ * (m_ + 1.0) / (te - ts) * pow((t-ts)/(te-ts), m_ ) * exp(-a_ *  pow((t-ts)/(te-ts), m_ + 1.0));

        scalar xb = 1.0 - exp(-a_ * pow((t-ts)/(te-ts), m_ + 1.0));

        scalar xb1 = 1.0 - exp(-a_ * pow((t+1e-10-ts)/(te-ts), m_ + 1.0));
        scalar xb2 = 1.0 - exp(-a_ * pow((t-1e-10-ts)/(te-ts), m_ + 1.0));

        scalar dxbdtNum = (xb1 - xb2)/2/1e-10;

        Info << "xb = " << xb << ", theta = " << mesh_.time().timeName() << ", theta = " << (mesh_.time().value()) << ", dTheta =  " << (mesh_.time().value()) - tStart_ << endl;
        Info << "dxbdtNum = " << dxbdtNum << ", dxbdt = " << dxbdt << endl;

        label cellZoneIndex = mesh_.cellZones().findZoneID(cellZoneName_);

        if(cellZoneIndex > -1)
        {
            const volScalarField& rho =  mesh_.lookupObject<volScalarField>("rho");
            scalar massZone = 0.0;
            scalar volZone = 0.0;

            forAll(mesh_.cellZones()[cellZoneIndex], czi)
            {
                label celli = mesh_.cellZones()[cellZoneIndex][czi];
                massZone += mesh_.V()[celli]*rho[celli];
                volZone += mesh_.V()[celli];
            }

            scalar fuelMass = massZone/(AFRatio_+1.0);

            scalar fuelHeat = fuelMass * fuelHi_ * combEff_;

            scalar qDot = fuelHeat*dxbdt;

            forAll(mesh_.cellZones()[cellZoneIndex], czi)
            {
                label celli = mesh_.cellZones()[cellZoneIndex][czi];
                qComb_[celli] = qDot / volZone;
            }

        }

        WiebeSummary_ << t << "\t" << xb << endl;

    }


}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
