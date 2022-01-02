/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "RIF.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace regionModels
{
namespace flameletCombustionModels
{

void RIF::initialize
(
    const scalarField& speciesInAir,
    const label& fuelIndex,
    const scalar& Tair,
    const scalar& Tfuel,
    const scalar& fuelHl
)
{

    IOdictionary chemistryProperties
    (
        IOobject
        (
            "chemistryProperties",
            regionMesh().time().constant(),
            regionMesh(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    chemistryProperties.remove("fuelHl");
    chemistryProperties.add("fuelHl", fuelHl);
    chemistryProperties.regIOobject::write();

    Info << "******* SETTING NEW FLAMELET *********" << endl;

    Info << "initialize, fuel index = " << fuelIndex  << endl;

    // set temperature at boundaries

    label airPatch = regionMesh().boundaryMesh().findPatchID(airInletName_);
    label fuelPatch = regionMesh().boundaryMesh().findPatchID(fuelInletName_);

    gasHThermoPhysics airMixture = 0.0 * gasProperties_[0];
    gasHThermoPhysics fuelMixture = 0.0 * gasProperties_[0];

    volScalarField Cp = thermo_.Cp();


    if(regionMesh().foundObject<volScalarField>("T"))
    {

        Info << "found T" << endl;

        volScalarField& Tt = const_cast<volScalarField&>
        (
            regionMesh().lookupObject<volScalarField>("T")
        );

        volScalarField::Boundary& bTt = Tt.boundaryFieldRef();

        forAll(Tt.boundaryField()[airPatch], facei)
        {
            bTt[airPatch][facei] = Tair;
        }

        Info << "Tt 0 air = " << Tt.boundaryField()[airPatch][0] << ", Tair = " << Tair << endl;

        forAll(Tt.boundaryField()[fuelPatch], facei)
        {
            bTt[fuelPatch][facei] = Tfuel;
        }

        Info << "Tt 0 fuel = " << Tt.boundaryField()[fuelPatch][0] << ", Tfuel = " << Tfuel << endl;

        Tt.correctBoundaryConditions();

    }

    // set enthalpy and species at the boundaries

    volScalarField& hs = thermo_.he();

    volScalarField& Tt = const_cast<volScalarField&>
    (
        regionMesh().lookupObject<volScalarField>("T")
    );

    Info << "Tt 0 air = " << Tt.boundaryField()[airPatch][0] << ", Tair = " << Tair << endl;
    Info << "Tt 0 fuel = " << Tt.boundaryField()[fuelPatch][0] << ", Tfuel = " << Tfuel << endl;

    Info << "T_ 0 air = " << T_.boundaryField()[airPatch][0] << ", Tair = " << Tair << endl;
    Info << "T_ 0 fuel = " << T_.boundaryField()[fuelPatch][0] << ", Tfuel = " << Tfuel << endl;

    Info << "fuelIndex = " << fuelIndex << ", name = " << Y_[fuelIndex].name() << endl;

    /*
    List<volScalarField::Boundary*> bY(Y_.size());

    forAll(bY, ns)
    {
        bY.append(&Y_[ns].boundaryFieldRef());
    }
    */
    
    forAll(Y_, ns)
    {
        
        volScalarField::Boundary& Ybf = Y_[ns].boundaryFieldRef();
        
        if(ns != fuelIndex)
        {
            forAll( Y_[ns].boundaryField()[airPatch], facei)
            {
                Ybf[airPatch][facei] = speciesInAir[ns];
            }
            forAll(Y_[ns].boundaryField()[fuelPatch], facei)
            {
                Ybf[fuelPatch][facei] = 0.0;
            }

            airMixture += Y_[ns].boundaryField()[airPatch][0]/gasProperties_[ns].W() * gasProperties_[ns];

        }
        else
        {

            forAll(Y_[ns].boundaryField()[airPatch], facei)
            {
                Ybf[airPatch][facei] = 0.0;
            }
            forAll(Y_[ns].boundaryField()[fuelPatch], facei)
            {
                Ybf[fuelPatch][facei] = 1.0;
            }

            fuelMixture += 1.0/gasProperties_[ns].W() * gasProperties_[ns];

        }

        Y_[ns].correctBoundaryConditions();

    }

    Info << "Tair = " << Tair << endl;
    Info << "Tfuel = " << Tfuel << endl;

    volScalarField::Boundary& bhs = hs.boundaryFieldRef();

    forAll(hs.boundaryField()[airPatch], facei)
    {
        bhs[airPatch][facei] = airMixture.Hs(pAv_, Tair);
    }

    forAll(thermo_.he().boundaryField()[fuelPatch], facei)
    {
        bhs[fuelPatch][facei] = fuelMixture.Hs(pAv_, Tfuel);
    }

    forAll(regionMesh().C(), celli)
    {
        const scalar x = regionMesh().C()[celli].x();
        //scalar Tnew = Tair + (Tfuel - Tair) * x;

        //Info << "Tnew = " << Tnew << endl;

        gasHThermoPhysics mixture = 0.0 * gasProperties_[0];
            scalar sumY = 0;
        forAll(Y_, ns)
        {
            if(ns != fuelIndex)
            {
                Y_[ns][celli] = (1.0 - x) * speciesInAir[ns];
                sumY += Y_[ns][celli];
            }
            else
            {
                Y_[ns][celli] = x;
                sumY += Y_[ns][celli];
            }
            mixture += Y_[ns][celli]/gasProperties_[ns].W() * gasProperties_[ns];
        }
        forAll(Y_, ns)
        {
            Y_[ns][celli] /= sumY;
        }

        hs[celli] = hs.boundaryField()[airPatch][0] + x * (hs.boundaryField()[fuelPatch][0] - hs.boundaryField()[airPatch][0]);

        scalar evapTerm = x*fuelHl;

        //Info << "hs = " << hs[celli] << ", Z = " << x << ", fuelHl = " << fuelHl << ", evapTerm = " << evapTerm << endl;

        hs[celli] -= evapTerm;

        if(evapTerm > 0)
        {
            hs[celli] = max(hs[celli], mixture.Hs(1e5, Tfuel));
        }
        //Info << "Z = " << x  << ", hs[celli] = " << hs[celli] << ", T[celli] = " << thermo_.T()[celli] << endl;

    }


    Info << "updating boundary composition" << endl;

    // update composition and temperature on the boundaries

    thermo_.correct();

    Info << "T air = " << T_.boundaryField()[airPatch][0] << endl;
    Info << "T fuel = " << T_.boundaryField()[fuelPatch][0] << endl;


    forAll(Y_, ns)
    {
        Y_[ns].write();
    }

    T_.write();

    Info << "RIF combustion model, finished initialization of the species and temperature in the mixture fraction space" << endl;

}

void RIF::initializeMultiFuel
(
    const scalarField& speciesInAir,
    const labelList& fuelLabels,
    const scalarField& fuelMassFractions,
    const scalar& Tair,
    const scalar& Tfuel,
    const scalar& fuelLHV
)
{
    Info << "initialize" << endl;

    // set temperature at boundaries

    label airPatch = regionMesh().boundaryMesh().findPatchID(airInletName_);
    label fuelPatch = regionMesh().boundaryMesh().findPatchID(fuelInletName_);

    gasHThermoPhysics airMixture = 0.0 * gasProperties_[0];
    gasHThermoPhysics fuelMixture = 0.0 * gasProperties_[0];

    if(regionMesh().foundObject<volScalarField>("T"))
    {
        volScalarField& Tt = const_cast<volScalarField&>
        (
            regionMesh().lookupObject<volScalarField>("T")
        );

        volScalarField::Boundary& bTt = Tt.boundaryFieldRef();

        forAll(Tt.boundaryField()[airPatch], facei)
        {
            bTt[airPatch][facei] = Tair;
        }

        forAll(Tt.boundaryField()[fuelPatch], facei)
        {
            bTt[fuelPatch][facei] = Tfuel;
        }

    }

    // set enthalpy and species at the boundaries

    volScalarField& hs = thermo_.he();

    volScalarField& Tt = const_cast<volScalarField&>
    (
        regionMesh().lookupObject<volScalarField>("T")
    );

    List<volScalarField::Boundary*> bY(Y_.size());

    forAll(bY, ns)
    {
        bY.append(&Y_[ns].boundaryFieldRef());
    }


    forAll(Y_, ns)
    {

        bool isNotFuel = true;
        label curFuelLabel = -1;
        forAll(fuelLabels, kk)
        {
            if(ns == fuelLabels[kk])
            {
                isNotFuel = false;
                curFuelLabel = kk;
            }
        }

        if(isNotFuel)
        {
            forAll( Y_[ns].boundaryField()[airPatch], facei)
            {
                bY[ns][airPatch][facei] = speciesInAir[ns];
            }
            forAll(Y_[ns].boundaryField()[fuelPatch], facei)
            {
                bY[ns][fuelPatch][facei] = 0.0;
            }

            airMixture += Y_[ns].boundaryField()[airPatch][0]/gasProperties_[ns].W() * gasProperties_[ns];
        }
        else
        {

            forAll( Y_[ns].boundaryField()[airPatch], facei)
            {
                bY[ns][airPatch][facei] = 0.0;
            }
            forAll(Y_[ns].boundaryField()[fuelPatch], facei)
            {
                bY[ns][fuelPatch][facei] = fuelMassFractions[curFuelLabel];
            }

            fuelMixture += fuelMassFractions[curFuelLabel]/gasProperties_[ns].W() * gasProperties_[ns];
       }

        Y_[ns].correctBoundaryConditions();
    }

    Info << "Tair = " << Tair << endl;
    Info << "Tfuel = " << Tfuel << endl;

    volScalarField::Boundary& bhs = hs.boundaryFieldRef();

    forAll(hs.boundaryField()[airPatch], facei)
    {
        bhs[airPatch][facei] = airMixture.Hs(pAv_, Tair);
    }

    forAll(thermo_.he().boundaryField()[fuelPatch], facei)
    {
        bhs[fuelPatch][facei] = fuelMixture.Hs(pAv_, Tfuel);
    }

    forAll(regionMesh().C(), celli)
    {

        const scalar x = regionMesh().C()[celli].x();
        scalar Tnew = Tair + (Tfuel - Tair) * x;

        Info << "Tnew = " << Tnew << endl;

        gasHThermoPhysics mixture = 0.0 * gasProperties_[0];
        scalar sumY = 0;

        forAll(Y_, ns)
        {

            bool isNotFuel = true;
            label curFuelLabel = -1;
            forAll(fuelLabels, kk)
            {
                if(ns == fuelLabels[kk])
                {
                    isNotFuel = false;
                    curFuelLabel = kk;
                }
            }

            if(isNotFuel)
            {
                Y_[ns][celli] = (1.0 - x) * speciesInAir[ns];
                sumY += Y_[ns][celli];
            }
            else
            {
                Y_[ns][celli] = fuelMassFractions[curFuelLabel] * x;
                sumY += Y_[ns][celli];
            }
            mixture += Y_[ns][celli]/gasProperties_[ns].W() * gasProperties_[ns];
        }

        forAll(Y_, ns)
        {
            Y_[ns][celli] /= sumY;
        }

        hs[celli] = hs.boundaryField()[airPatch][0] + x * (hs.boundaryField()[fuelPatch][0] - hs.boundaryField()[airPatch][0]);

    }


    Info << "updating boundary composition" << endl;

    // update composition and temperature on the boundaries

    thermo_.correct();

    forAll(Y_, ns)
    {
        Y_[ns].write();
    }
    T_.write();

    Info << "RIF combustion model, finished initialization of the species and temperature in the mixture fraction space" << endl;

}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace surfaceFilmModels
} // End namespace regionModels
} // End namespace Foam

// ************************************************************************* //


