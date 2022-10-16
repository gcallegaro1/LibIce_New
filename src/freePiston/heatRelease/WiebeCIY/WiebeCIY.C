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
    WiebeCIY

DESCRIPTION

AUTHOR


*/
// ------------------------------------------------------------------------- //

#include "WiebeCIY.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{

defineTypeNameAndDebug(WiebeCIY, 0);
addToRunTimeSelectionTable(heatRelease, WiebeCIY, dictionary);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

WiebeCIY::WiebeCIY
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
    Info << "constructing WiebeCIY" << endl;
}

// * * * * * * * * * * * * * * * * Destructors  * * * * * * * * * * * * * * //

WiebeCIY::~WiebeCIY()
{}

// * * * * * * * * * * * * *  Member Functions  * * * * * * * * * * * //


void WiebeCIY::update(const PtrList<gasHThermoPhysics>& thermoData)
{

    forAll(qComb_, celli)
    {
        qComb_[celli] = 0.0;
    }


    const scalar t = mesh_.time().value();

    const scalar dt = mesh_.time().deltaTValue();

    const scalar ts = tStart_;
    const scalar te = tStart_ + dtComb_;

    const volScalarField& Yfuel =
            (mesh_.lookupObject<volScalarField>("fuel"));

    const volScalarField& Yair =
            (mesh_.lookupObject<volScalarField>("air"));

    const volScalarField& Yprod =
            (mesh_.lookupObject<volScalarField>("burntProducts"));
    

    const volScalarField& rho =  mesh_.lookupObject<volScalarField>("rho");


    if(t > ts)
    {
        
        
        scalar stoichAF = (1.0 - stoichiometricMixtureFraction_)/stoichiometricMixtureFraction_;
        Info << "stoichiometric air/fuel ratio = " << stoichAF << endl;
        Info << "stoichiometricMixtureFraction = " << stoichiometricMixtureFraction_ << endl;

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

            const volScalarField& Ytfuel =
                    (mesh_.lookupObject<volScalarField>("Ytfuel"));

            const volScalarField& Ytair =
                    (mesh_.lookupObject<volScalarField>("Ytair"));

            const volScalarField& rho =  mesh_.lookupObject<volScalarField>("rho");
            
            scalar massZone = 0.0;
            scalar volZone = 0.0;

            fuelMass0_ = 0.0;            
            airMass0_ = 0.0;            
                
            forAll(mesh_.cellZones()[cellZoneIndex], czi)
            {
                label celli = mesh_.cellZones()[cellZoneIndex][czi];
                massZone += mesh_.V()[celli]*rho[celli];

                fuelMass0_ += Ytfuel[celli]*mesh_.V()[celli]*rho[celli];
                airMass0_ += Ytair[celli]*mesh_.V()[celli]*rho[celli];
                
                volZone += mesh_.V()[celli];
            }
            
            if(t < te)
            {
                Info << "Fuel to be burned: " << fuelMass0_ << endl;
                Info << "Air mass to be burned: " << airMass0_ << endl;
                
                Info << "current trapped A/F ratio: " << airMass0_ / (fuelMass0_ + SMALL) << endl;
            }

            scalar fToBurn = min(fuelMass0_, airMass0_/stoichAF);
            scalar airToBurn = stoichAF*fToBurn;
        



            //scalar fuelHeat = fuelMass * fuelHi_ * combEff_;

            //scalar qDot = fuelHeat*dxbdt;
            
            scalar fuelDot = -fToBurn * dxbdt; 
            scalar airDot = -airToBurn * dxbdt; 
            scalar prodDot = -fuelDot - airDot; 
            
            label fuelIndex = -1;
            label airIndex = -1;
            label prodIndex = -1;
            
            forAll(thermoData, ti)
            {
                if(thermoData[ti].name() == "fuel")
                {
                    fuelIndex = ti;
                }
                if(thermoData[ti].name() == "air")
                {
                    airIndex = ti;
                }
                if(thermoData[ti].name() == "burntProducts")
                {
                    prodIndex = ti;
                }
            }

            forAll(mesh_.cellZones()[cellZoneIndex], czi)
            {
                label celli = mesh_.cellZones()[cellZoneIndex][czi];


                rrFuel_[celli] = combEff_ * fuelDot / volZone;
                rrAir_[celli] =  combEff_ * airDot / volZone;
                rrProducts_[celli] =  combEff_ * prodDot / volZone;
                
                qComb_[celli] = 
                              - rrFuel_[celli] * thermoData[fuelIndex].Hf()
                              - rrAir_[celli] * thermoData[airIndex].Hf()
                              - rrProducts_[celli] * thermoData[prodIndex].Hf();
                
            }
               
        }

        WiebeSummary_ << t << "\t" << xb << endl;

    }


}

void WiebeCIY::setIgnitionTime(const scalar ts)
{
    tStart_ = ts;

    label cellZoneIndex = mesh_.cellZones().findZoneID(cellZoneName_);


    if(cellZoneIndex > -1)
    {


        const volScalarField& Yfuel =
                (mesh_.lookupObject<volScalarField>("fuel"));

        const volScalarField& Yair =
                (mesh_.lookupObject<volScalarField>("air"));

        
        const volScalarField& rho =  mesh_.lookupObject<volScalarField>("rho");

        fuelMass0_ = 0.0;            
        airMass0_ = 0.0;            
            
        scalar massZone = 0.0;
        scalar volZone = 0.0;

        forAll(mesh_.cellZones()[cellZoneIndex], czi)
        {
            label celli = mesh_.cellZones()[cellZoneIndex][czi];
            massZone += mesh_.V()[celli]*rho[celli];

            fuelMass0_ += Yfuel[celli]*mesh_.V()[celli]*rho[celli];
            airMass0_ += Yair[celli]*mesh_.V()[celli]*rho[celli];
            
            volZone += mesh_.V()[celli];
        }
        
        Info << "Fuel mass at spark time: " << fuelMass0_ << endl;
        Info << "Air mass at spark time: " << airMass0_ << endl;


    }    
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
