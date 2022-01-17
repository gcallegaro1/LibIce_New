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
#include "scalarDissipationRate.H"
#include "fvCFD.H"
#include "vector.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace regionModels
{
namespace flameletCombustionModels
{

void RIF::updateMixingFieldDistribution(const scalar& avgChiSt, const scalar& maxZ)
{
    scalarField z(Chi_.internalField().size(), 0.0);
    if(maxZ < SMALL)
    {
        forAll(z, celli)
        {
            Chi_[celli] = 0.0;
        }

        return;
    }

    maxZ_ = maxZ;

    updateP();

    volScalarField::Internal& chiF = Chi_;

    scalarField& ichi = chiF;


    forAll(z, celli)
    {
        z[celli] = regionMesh().C()[celli].x();
    }

    Info << "Updating Chi, average is " << avgChiSt  << ", max Z = " << maxZ_  << ", efficiency is " << chiEff_ << endl;

    if(avgChiSt > SMALL)
    {
        if(solveUpToMaxZ_)
        {
            ichi = chiEff_*sdr_->ChiZ(z/maxZ_, avgChiSt);
        }
        else
        {
            ichi = chiEff_*sdr_->ChiZ(z, avgChiSt);
        }
    }

//    Chi_.boundaryField()[fuelInletIndex_] = SMALL;
//    Chi_.boundaryField()[airInletIndex_] = SMALL;

    Chi_.boundaryFieldRef()[fuelInletIndex_] = 0;
    Chi_.boundaryFieldRef()[airInletIndex_] = 0;

    Info << "Updated Chi, max = " << max(Chi_).value() << ", min = " << min(Chi_).value() << endl;

//    Pout << "Updated Chi, max = " << max(Chi_.internalField()) << ", min = " << min(Chi_.internalField()) << endl;

    if(solveUpToMaxZ_)
    {
        forAll(z, celli)
        {
            if(z[celli] > maxZ_)
            {
                Chi_[celli] = 0.0;
            }
        }
    }

}

void RIF::evolveRegion()
{

    Info << "RIF::evolveRegion()" << endl;


    volScalarField dpdt = fvc::ddt(p_);

    forAll(regionMesh().C(), celli)
    {
        scalar x = regionMesh().C()[celli].x();

        dpdt[celli] = dpdt[celli] * (1- x);
       
    }

    label airPatch = regionMesh().boundaryMesh().findPatchID(airInletName_);

    scalar time = regionMesh().time().value();
    scalar deltaTValue = regionMesh().time().deltaTValue();

    dimensionedScalar deltaT = regionMesh().time().deltaT();

    scalar timeFraction = 1.0 / scalar(nSubCycles_);
    dimensionedScalar flowTime = timeFraction * deltaT;
    dimensionedScalar chemTime = 0.5 * timeFraction * deltaT;

    volScalarField TcorrEvap = thermo_.T();
    volScalarField Cp = thermo().Cp();

    if(includeFuelEvaporationOnRR_)
    {
        forAll(TcorrEvap, celli)
        {
            scalar curZ = regionMesh().C()[celli].x();
            scalar deltaTempEvap = curZ * fuelHl_/Cp[celli];
            TcorrEvap[celli] = max(TMinForRR_, TcorrEvap[celli]-deltaTempEvap);
        }
    }

    scalar maxTCorrEvap = max(TcorrEvap).value();
    scalar minTCorrEvap = min(TcorrEvap).value();

    reduce(maxTCorrEvap, maxOp<scalar>());
    reduce(minTCorrEvap, minOp<scalar>());

    if(includeFuelEvaporationOnRR_)
    {
        Info << "fuel evaporation included, max T = " << maxTCorrEvap
               << " K, min T = " << minTCorrEvap << " K, fuel Hl = " << fuelHl_ << " kJ/kg" << endl;
    }

    #include "solveInOneStep.H"

    rho_  = thermo_.rho();

    computedVirtualSpeciesDistribution_ = false;

    Info << "Finished evolving RIF region" << endl;

}

void RIF::updateTemperatureField()
{

    //Info << "RIF::updateTemperatureField()" << endl;

    updateP();

    volScalarField dpdt = fvc::ddt(p_);

//    dpdtAv() = dpdt.weightedAverage(regionMesh().V()).value();

    label airPatch = regionMesh().boundaryMesh().findPatchID(airInletName_);
    label fuelPatch = regionMesh().boundaryMesh().findPatchID(fuelInletName_);

    scalar time = regionMesh().time().value();
    scalar deltaTValue = regionMesh().time().deltaTValue();

    dimensionedScalar deltaT = regionMesh().time().deltaT();

    scalar timeFraction = 1.0 / scalar(nSubCycles_);
    dimensionedScalar flowTime = timeFraction * deltaT;
    dimensionedScalar chemTime = 0.5 * timeFraction * deltaT;

    scalar tAirBoundary = -GREAT;
    scalar hAirBoundary = -GREAT;
    scalar tFuelBoundary = -GREAT;
    scalar hFuelBoundary = -GREAT;

    volScalarField& hs = thermo().he();

    {

        volScalarField Cp = thermo().Cp();

        if(regionMesh().foundObject<volScalarField>("T"))
        {
            volScalarField& Tt = const_cast<volScalarField&>
            (
                regionMesh().lookupObject<volScalarField>("T")
            );

            volScalarField::Boundary& bTt = Tt.boundaryFieldRef();

            forAll(Tt.boundaryField()[airPatch], facei)
            {
                scalar Told = Tt.boundaryField()[airPatch][facei];
                scalar& Tnew = bTt[airPatch][facei];

                Tnew = Told + dpdt.boundaryField()[airPatch][facei]/Cp.boundaryField()[airPatch][facei]/rho_.boundaryField()[airPatch][facei] * regionMesh().time().deltaT().value();

            }

            thermo_.correct();

            if(Tt.boundaryField()[airPatch].size() > 0)
            {
                tAirBoundary = Tt.boundaryField()[airPatch][0];
                hAirBoundary = hs.boundaryField()[airPatch][0];
            }

            if(Tt.boundaryField()[fuelPatch].size() > 0)
            {
                tFuelBoundary = Tt.boundaryField()[fuelPatch][0];
                hFuelBoundary = hs.boundaryField()[fuelPatch][0];
            }

        }

        reduce(tFuelBoundary, maxOp<scalar>());
        reduce(hFuelBoundary, maxOp<scalar>());
        reduce(tAirBoundary, maxOp<scalar>());
        reduce(hAirBoundary, maxOp<scalar>());


        Info << "flamelet : " << flameletIndex_ << ", T fuel = " << tFuelBoundary << " K, T air = " << tAirBoundary << " K" << endl;
//        Info << "h fuel = " << hFuelBoundary << endl;
//        Info << "h air = " << hAirBoundary << endl;

//      update again the mixing line after the estimation of the air temperature

        forAll(regionMesh().C(), celli)
        {
            const scalar x = regionMesh().C()[celli].x();

            gasHThermoPhysics mixture = 0.0 * gasProperties_[0];

            scalar sumY = 0;

            hs[celli] = hAirBoundary + x * (hFuelBoundary - hAirBoundary);

            scalar evapTerm = x*fuelHl_;

            hs[celli] -= evapTerm;

            hs[celli] = max(hs[celli], hFuelBoundary);

        }

        hs.correctBoundaryConditions();
        thermo_.correct();

        rho_  = thermo_.rho();

    }

    computedVirtualSpeciesDistribution_ = false;

//    Info << "Finished updating temperature field" << endl;

}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace surfaceFilmModels
} // End namespace regionModels
} // End namespace Foam




// ************************************************************************* //

