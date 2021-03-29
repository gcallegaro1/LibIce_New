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

#include "TRIF.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "scalarDissipationRate.H"
#include "fvCFD.H"
#include "vector.H"
#include "fvMatrix.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace regionModels
{
namespace flameletCombustionModels
{

void TRIF::updateMixingFieldDistribution(const scalar& avgChiSt, const scalar& maxZ)
{

    maxZ_ = maxZ;

    updateP();

    volScalarField::Internal& chii = Chi_;
    scalarField& ichi = chii;
    scalarField z(ichi.size(), 0.0);

    forAll(z, celli)
    {
        z[celli] = regionMesh().C()[celli].x();
    }

    if(verbose_)
    {
        Info << "Updating Chi, average is" << avgChiSt  << ", max Z = " << maxZ_  << ", efficiency is " << chiEff_ << endl;
    }

    if(avgChiSt > SMALL)
    {
        if(solveUpToMaxZ_)
        {
            ichi = chiEff_*sdr_->ChiZ(z/min(maxZ_, 1.0), avgChiSt);
        }
        else
        {
            ichi = chiEff_*sdr_->ChiZ(z, avgChiSt);
        }
    }

    Chi_.boundaryFieldRef()[fuelInletIndex_] = SMALL;
    Chi_.boundaryFieldRef()[airInletIndex_] = SMALL;

    if(verbose_)
    {
        volScalarField::Internal& iChi = Chi_;
        Info << "Updated Chi, max = " << max(iChi) << ", min = " << min(iChi) << endl;
    }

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

void TRIF::evolveRegion()
{

    if(verbose_)
    {
        Info << "TRIF::evolveRegion()" << endl;
    }

    //scalar timeOld = regionMesh().time().elapsedCpuTime();
    //scalar timeNew = regionMesh().time().elapsedCpuTime();
    //scalar deltaTCPU = timeOld - timeNew;

    volScalarField dpdt = fvc::ddt(p_);

    label airPatch = regionMesh().boundaryMesh().findPatchID(airInletName_);

    //scalar time = regionMesh().time().value();
    //scalar deltaTValue = regionMesh().time().deltaTValue();

    dimensionedScalar deltaT = regionMesh().time().deltaT();

    scalar timeFraction = 1.0 / scalar(nSubCycles_);
    dimensionedScalar flowTime = timeFraction * deltaT;
    dimensionedScalar chemTime = 0.5 * timeFraction * deltaT;

    volScalarField TcorrEvap = thermo_.T();
    volScalarField Cp = thermo().Cp();

    if(!StrangSplit_)
    {
        #include "solveTabulatedChemistryTRIF.H"
    }
    else
    {
        #include "solveTabulatedChemistryStrangSplitTRIF.H"
    }
    rho_  = thermo_.rho();

    if(verbose_)
    {
        Info << "Finished evolving TRIF region" << endl;
    }

    computedVirtualSpeciesDistribution_ = false;
}

void TRIF::updateTemperatureField()
{

    if(verbose_)
    {
        Info << "TRIF::updateTemperatureField()" << endl;
    }

    updateP();

    volScalarField dpdt = fvc::ddt(p_);

    label airPatch = regionMesh().boundaryMesh().findPatchID(airInletName_);
    label fuelPatch = regionMesh().boundaryMesh().findPatchID(fuelInletName_);

    //scalar time = regionMesh().time().value();
    //scalar deltaTValue = regionMesh().time().deltaTValue();

    dimensionedScalar deltaT = regionMesh().time().deltaT();

    scalar timeFraction = 1.0 / scalar(nSubCycles_);
    dimensionedScalar flowTime = timeFraction * deltaT;
    dimensionedScalar chemTime = 0.5 * timeFraction * deltaT;

    scalar tAirBoundary = -GREAT;
    scalar hAirBoundary = -GREAT;
    scalar tFuelBoundary = -GREAT;
    scalar hFuelBoundary = -GREAT;
    scalar huFuelBoundary = -GREAT;
    scalar htFuelBoundary = -GREAT;
    scalar huAirBoundary = -GREAT;
    scalar htAirBoundary = -GREAT;
    scalar tuFuelBoundary = -GREAT;
    scalar tuAirBoundary = -GREAT;

    volScalarField& hs = thermo().he();

    // update Temperature field
    {

        volScalarField Cp = thermo().Cp();

        volScalarField Cpu
        (
            IOobject
            (
                "Cpu",
                regionMesh().time().timeName(),
                regionMesh(),
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            regionMesh(),
            dimensionedScalar
            (
                "zero", Cp.dimensions(), 0.0
            ),
            fixedValueFvPatchScalarField::typeName
        );

        forAll(Cpu, celli)
        {
            gasHThermoPhysics uMixture = 0.0 * gasProperties_[0];
            forAll(Y_, ns)
            {
                uMixture += Ytracers_[ns][celli] / gasProperties_[ns].W() * gasProperties_[ns];
            }

            Cpu[celli] = uMixture.Cp(p_[celli], Tu_[celli]);

        }

        volScalarField::Boundary& bCpu = Cpu.boundaryFieldRef();

        forAll(Cpu.boundaryField(), patchi)
        {
            forAll(Cpu.boundaryField()[patchi], facei)
            {
                gasHThermoPhysics uMixture = 0.0 * gasProperties_[0];
                forAll(Y_, ns)
                {
                    uMixture += Ytracers_[ns].boundaryField()[patchi][facei] / gasProperties_[ns].W() * gasProperties_[ns];
                }

                bCpu[patchi][facei]  = uMixture.Cp(p_.boundaryField()[patchi][facei], Tu_.boundaryField()[patchi][facei]);
            }
        }


        if(regionMesh().foundObject<volScalarField>("T"))
        {

            volScalarField& Tt = const_cast<volScalarField&>
            (
                regionMesh().lookupObject<volScalarField>("T")
            );

            volScalarField::Boundary& bTt = Tt.boundaryFieldRef();
            volScalarField::Boundary& bTu = Tu_.boundaryFieldRef();
            volScalarField::Boundary& bhu = hu_.boundaryFieldRef();

            forAll(Tt.boundaryField()[airPatch], facei)
            {
                scalar Told = Tt.boundaryField()[airPatch][facei];
                scalar& Tnew = bTt[airPatch][facei];

                Tnew = Told + dpdt.boundaryField()[airPatch][facei]/Cp.boundaryField()[airPatch][facei]/rho_.boundaryField()[airPatch][facei] * regionMesh().time().deltaT().value();

                Pout << "Air temperature is = " << Tnew << ", density = " << rho_.boundaryField()[airPatch][facei] << ", pressure = " << p_.boundaryField()[airPatch][facei]
                        << ", ip = " << p_[0] << ", pav = " << pAv() << ", dpdt = " << dpdt.boundaryField()[airPatch][facei] << ", Cp = " << Cp.boundaryField()[airPatch][facei] << endl;


            }

            forAll(Tu_.boundaryField()[airPatch], facei)
            {
                scalar Tuold = Tu_.boundaryField()[airPatch][facei];
                scalar& Tnew = bTu[airPatch][facei];

                Tnew = Tuold + dpdt.boundaryField()[airPatch][facei]/Cpu.boundaryField()[airPatch][facei]/rhou_.boundaryField()[airPatch][facei] * regionMesh().time().deltaT().value();

                Pout << "Fresh air temperature is = " << Tnew << ", density = " << rhou_.boundaryField()[airPatch][facei] << ", pressure = " << p_.boundaryField()[airPatch][facei]
                        << ", ip = " << p_[0] << ", pav = " << pAv() << ", dpdt = " << dpdt.boundaryField()[airPatch][facei] << ", Cp = " << Cp.boundaryField()[airPatch][facei] << endl;

                gasHThermoPhysics uMixture = 0.0 * gasProperties_[0];

                forAll(Y_, ns)
                {
                    uMixture += Ytracers_[ns].boundaryField()[airPatch][facei] / gasProperties_[ns].W() * gasProperties_[ns];
                }

                bhu[airPatch][facei] = uMixture.Ha(p_.boundaryField()[airPatch][facei], Tnew);

            }


            thermo_.correct();
            hu_.correctBoundaryConditions();

            if(Tt.boundaryField()[airPatch].size() > 0)
            {
                tAirBoundary = Tt.boundaryField()[airPatch][0];
                hAirBoundary = hs.boundaryField()[airPatch][0];

                huAirBoundary = hu_.boundaryField()[airPatch][0];
                htAirBoundary = h_.boundaryField()[airPatch][0];
                tuAirBoundary = Tu_.boundaryField()[airPatch][0];
            }

            if(Tt.boundaryField()[fuelPatch].size() > 0)
            {
                tFuelBoundary = Tt.boundaryField()[fuelPatch][0];
                hFuelBoundary = hs.boundaryField()[fuelPatch][0];

                huFuelBoundary = hu_.boundaryField()[fuelPatch][0];
                htFuelBoundary = h_.boundaryField()[fuelPatch][0];
                tuFuelBoundary = Tu_.boundaryField()[fuelPatch][0];
            }

        }

        reduce(tFuelBoundary, maxOp<scalar>());
        reduce(hFuelBoundary, maxOp<scalar>());
        reduce(tAirBoundary, maxOp<scalar>());
        reduce(hAirBoundary, maxOp<scalar>());

        reduce(huAirBoundary, maxOp<scalar>());
        reduce(htAirBoundary, maxOp<scalar>());
        reduce(tuAirBoundary, maxOp<scalar>());

        reduce(huFuelBoundary, maxOp<scalar>());
        reduce(htFuelBoundary, maxOp<scalar>());
        reduce(tuFuelBoundary, maxOp<scalar>());

        if(verbose_)
        {
            Info << "T fuel = " << tFuelBoundary << endl;
            Info << "T air = " << tAirBoundary << endl;
            Info << "h fuel = " << hFuelBoundary << endl;
            Info << "h air = " << hAirBoundary << endl;
            Info << "hu fuel = " << huFuelBoundary << endl;
            Info << "hu air = " << huAirBoundary << endl;
        }

//      update again the mixing line after the estimation of the air temperature

        forAll(regionMesh().C(), celli)
        {
            const scalar x = regionMesh().C()[celli].x();

            gasHThermoPhysics mixture = 0.0 * gasProperties_[0];

            //scalar sumY = 0;

            hs[celli] = hAirBoundary + x * (hFuelBoundary - hAirBoundary);

            scalar evapTerm = x*fuelHl_;

            hs[celli] -= evapTerm;

            hs[celli] = max(hs[celli], hFuelBoundary);

        }

        hs.correctBoundaryConditions();
        thermo_.correct();

        rho_  = thermo_.rho();

        forAll(regionMesh().C(), celli)
        {
            const scalar x = regionMesh().C()[celli].x();
            gasHThermoPhysics mixture = 0.0 * gasProperties_[0];
            forAll(Y_, ns)
            {
                mixture += Y_[ns][celli] / gasProperties_[ns].W() * gasProperties_[ns];
            }

            h_[celli] = mixture.Ha(p_[celli], T_[celli]);

            if(fcl_->assumeMixingLine())
            {
                hu_[celli] = huAirBoundary;
            }
            else
            {
                hu_[celli] = huAirBoundary + x * (huFuelBoundary - huAirBoundary);
            }

            gasHThermoPhysics uMixture = 0.0 * gasProperties_[0];
            forAll(Y_, ns)
            {
                uMixture += Ytracers_[ns][celli] / gasProperties_[ns].W() * gasProperties_[ns];
            }

            Tu_[celli] = uMixture.THa(hu_[celli], p_[celli], Tu_[celli]);

        }

    }

    volScalarField::Internal& iTu = Tu_;

    scalar maxtu = max(iTu).value();
    reduce(maxtu, maxOp<scalar>());

    updateHHu();

    if(verbose_)
    {
        Info << "max Tu utf = " << maxtu << endl;
    }

    c0_ = fcl_->c0
    (
        regionMesh().time().deltaTValue(),
        zForLibrary_,
        z2ForLibrary_,
        normalizedC_,
        c2ForLibrary_,
        chiForLibrary_,
        Tu_,
        p_,
        shSourceForLibrary_
    );

    cMax_ = fcl_->cMax
    (
        regionMesh().time().deltaTValue(),
        zForLibrary_,
        z2ForLibrary_,
        normalizedC_,
        c2ForLibrary_,
        chiForLibrary_,
        Tu_,
        p_,
        shSourceForLibrary_
    );

    if(!fcl_->useNormalizedC())
    {
//        normalizedC_ = (c_ - c0_)/((cMax_ - c0_)+SMALL);
        normalizedC_ = (c_)/((cMax_ - c0_)+SMALL);
    }
    else
    {
        normalizedC_ = c_;
    }

    //Info << "max normalized C = " << max(normalizedC_).value() << endl;

    fcl_->updateComposition
    (
        Y_,
        Youtput_,
        zForLibrary_,
        z2ForLibrary_,
        normalizedC_,
        c2ForLibrary_,
        chiForLibrary_,
        Tu_,
        p_
    );

    forAll(Youtput_, i)
    {
        Info << "Youtput " << i << ", max = " << max(Youtput_[i]) << ", min = " << min(Youtput_[i]) << endl;
    }

    virtualFuelZ_ == Y_[fuelIndex_];
    virtualO2Z_ == Y_[o2Index_];
    virtualCO2Z_ == Y_[co2Index_];
    virtualCOZ_ == Y_[coIndex_];
    virtualH2OZ_ == Y_[h2oIndex_];
    virtualN2Z_ == Y_[n2Index_];
    virtualH2Z_ == Y_[h2Index_];


    computedVirtualSpeciesDistribution_ = false;



    if(verbose_)
    {
        Info << "Finished updating temperature field" << endl;
    }
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace surfaceFilmModels
} // End namespace regionModels
} // End namespace Foam




// ************************************************************************* //

