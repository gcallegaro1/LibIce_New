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

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace regionModels
{
namespace flameletCombustionModels
{

void TRIF::initialize
(
    const scalarField& speciesInAir,
    const label& fuelIndex,
    const scalar& Tair,
    const scalar& Tfuel,
    const scalar& fuelHl
)
{


    chemistry_.remove("fuelHl");
    chemistry_.add("fuelHl", fuelHl);
    chemistry_.regIOobject::write();

    Info << "******* SETTING NEW FLAMELET *********" << endl;

    if(verbose_)
    {
        Info << "initialize, fuel index = " << fuelIndex  << endl;
    }
    // set temperature at boundaries

    label airPatch = regionMesh().boundaryMesh().findPatchID(airInletName_);
    label fuelPatch = regionMesh().boundaryMesh().findPatchID(fuelInletName_);

    gasHThermoPhysics airMixture = 0.0 * gasProperties_[0];
    gasHThermoPhysics fuelMixture = 0.0 * gasProperties_[0];

    volScalarField Cp = thermo_.Cp();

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

        Tt.correctBoundaryConditions();

    }

    // set enthalpy and species at the boundaries

    volScalarField& hs = thermo_.he();

    volScalarField& Tt = const_cast<volScalarField&>
    (
        regionMesh().lookupObject<volScalarField>("T")
    );

    if(verbose_)
    {

        Info << "Tt 0 air = " << Tt.boundaryField()[airPatch][0] << ", Tair = " << Tair << endl;
        Info << "Tt 0 fuel = " << Tt.boundaryField()[fuelPatch][0] << ", Tfuel = " << Tfuel << endl;

        Info << "T_ 0 air = " << T_.boundaryField()[airPatch][0] << ", Tair = " << Tair << endl;
        Info << "T_ 0 fuel = " << T_.boundaryField()[fuelPatch][0] << ", Tfuel = " << Tfuel << endl;

        Info << "fuelIndex = " << fuelIndex << ", name = " << Y_[fuelIndex].name() << endl;
    }

    List<volScalarField::Boundary*> bY(Y_.size());

    forAll(bY, ns)
    {
        bY.append(&Y_[ns].boundaryFieldRef());
    }

    forAll(Y_, ns)
    {
        if(ns != fuelIndex)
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
                 bY[ns][fuelPatch][facei] = 1.0;
            }

            fuelMixture += 1.0/gasProperties_[ns].W() * gasProperties_[ns];

        }


        Y_[ns].correctBoundaryConditions();
    }

    volScalarField::Boundary& bhs = hs.boundaryFieldRef();

    if(verbose_)
    {
        Info << "Tair = " << Tair << endl;
        Info << "Tfuel = " << Tfuel << endl;
    }
    forAll(hs.boundaryField()[airPatch], facei)
    {
        bhs[airPatch][facei] = airMixture.Hs(pAv_, Tair);
    }

    forAll(thermo_.he().boundaryField()[fuelPatch], facei)
    {
       bhs[fuelPatch][facei] = fuelMixture.Hs(pAv_, Tfuel);
    }

    List<volScalarField::Boundary*> bYtracers(Ytracers_.size());

    forAll(bY, ns)
    {
        bYtracers.append(&Ytracers_[ns].boundaryFieldRef());
    }


    forAll(regionMesh().C(), celli)
    {
        const scalar x = regionMesh().C()[celli].x();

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

        if(fcl_->assumeMixingLine())
        {

            forAll(Ytracers_, kk)
            {
                Ytracers_[kk] = speciesInAir[kk];

                forAll(Ytracers_[kk].boundaryField(), patchi)
                {
                    forAll(Ytracers_[kk].boundaryField()[patchi], facei)
                    {
                        bYtracers[kk][patchi][facei] = speciesInAir[kk];
                    }
                }

            }
        }
        else
        {

            forAll(Ytracers_, kk)
            {
                Ytracers_[kk] = Y_[kk];

                forAll(Ytracers_[kk].boundaryField(), patchi)
                {
                    forAll(Ytracers_[kk].boundaryField()[patchi], facei)
                    {
                        bYtracers[kk][patchi][facei] = Y_[kk].boundaryField()[patchi][facei];
                    }
                }

            }

        }

        hs[celli] = hs.boundaryField()[airPatch][0] + x * (hs.boundaryField()[fuelPatch][0] - hs.boundaryField()[airPatch][0]);

        scalar evapTerm = x*fuelHl;

        hs[celli] -= evapTerm;

        hs[celli] = max(hs[celli], mixture.Hs(1e5, Tfuel));


    }


    //forAll(rho_, celli)
    {
        label celli = 0;
        Info << "INITIALIZE" << endl;
        forAll(Y_, ns)
        {
            Info << Y_[ns].name() << " = " << Y_[ns][celli] << endl;
        }
        Info << "T = " << T_[celli] << ", hs = " << hs[celli] << ", h = " << h_[celli] << endl;
    }

    if(verbose_)
    {
        Info << "updating boundary composition" << endl;
    }
    // update composition and temperature on the boundaries

    thermo_.correct();

    Info << "pre initialized hhu" << endl;
    initializeHHu();
    Info << "post initialized hhu" << endl;

    if(verbose_)
    {
        Info << "T air = " << T_.boundaryField()[airPatch][0] << endl;
        Info << "T fuel = " << T_.boundaryField()[fuelPatch][0] << endl;
    }

    forAll(Y_, ns)
    {
        Y_[ns].write();
        Ytracers_[ns].write();
    }

    T_.write();

    // set Tu

    volScalarField::Boundary& bTu = Tu_.boundaryFieldRef();


    if(fcl_->assumeMixingLine())
    {
        Tu_ = Tair;

        forAll(regionMesh().boundary(), patchi)
        {
            forAll(regionMesh().boundary()[patchi],facei)
            {
                bTu[patchi][facei] = Tair;
            }
        }

    }
    else
    {
        Tu_ = T_;
    }

    Tu_.write();

    //#include "createFieldsForTabulation.H"

    normalizedC_ = 0.0;
    volScalarField c0L = fcl_->c0(regionMesh().time().deltaTValue(), zForLibrary_, z2ForLibrary_, normalizedC_, c2ForLibrary_, chiForLibrary_, Tu_, p_, shSourceForLibrary_);

    //c0_.internalField() = c0L.internalField();

    volScalarField::Internal& c0i = c0_;
    volScalarField::Internal& c0Li = c0L;

    c0i = c0Li;

    volScalarField::Boundary& bc0 = c0_.boundaryFieldRef();

    forAll(c0_.boundaryField(), patchi)
    {
        forAll(c0_.boundaryField()[patchi], facei)
        {
            bc0[patchi][facei] = c0L.boundaryField()[patchi][facei];
        }
    }

    if(verbose_)
    {
        Info << "c0 BA = " << c0_.boundaryField()[airInletIndex_] << endl;
        Info << "c0 BF = " << c0_.boundaryField()[fuelInletIndex_] << endl;
    }
    volScalarField cMaxL = fcl_->cMax(regionMesh().time().deltaTValue(), zForLibrary_, z2ForLibrary_, normalizedC_, c2ForLibrary_, chiForLibrary_, Tu_, p_, shSourceForLibrary_);

    //cMax_.internalField() = cMaxL.internalField();

    volScalarField::Internal& cMaxi = cMax_;
    volScalarField::Internal& cMaxLi = cMaxL;

    cMaxi = cMaxLi;

    volScalarField::Boundary& bcMax = cMax_.boundaryFieldRef();

    forAll(cMax_.boundaryField(), patchi)
    {
        forAll(cMax_.boundaryField()[patchi], facei)
        {
            bcMax[patchi][facei] = cMaxL.boundaryField()[patchi][facei];
        }
    }

    volScalarField::Boundary& bc = c_.boundaryFieldRef();
    volScalarField::Boundary& bnormalizedc = normalizedC_.boundaryFieldRef();

    if(!fcl_->useNormalizedC())
    {
        //c_ = c0_;
        c_ = 0.0;

        forAll(c_.boundaryField(), patchi)
        {
            forAll(c_.boundaryField()[patchi], facei)
            {
                //c_.boundaryField()[patchi][facei] = c0_.boundaryField()[patchi][facei];
                bc[patchi][facei] = 0.0;
            }
        }

    }
    else
    {

        c_ = 0.0;

        forAll(c_.boundaryField(), patchi)
        {
            forAll(c_.boundaryField()[patchi], facei)
            {
                bc[patchi][facei] = 0.0;
            }
        }

        normalizedC_ = c_;

        forAll(c_.boundaryField(), patchi)
        {
            forAll(c_.boundaryField()[patchi], facei)
            {
                bnormalizedc[patchi][facei] = 0.0;
            }
        }

    }

    normalizedC_.write();
    c0_.write();
    cMax_.write();
    c_.write();

    checkBoundaries();

    forAll(Y_, i)
    {
        Y_[i].write();
    }

    Info << "TRIF combustion model, finished initialization of the species and temperature in the mixture fraction space" << endl;

}

void TRIF::initializeMultiFuel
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

    Info << "TRIF combustion model, finished initialization of the species and temperature in the mixture fraction space" << endl;

}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace surfaceFilmModels
} // End namespace regionModels
} // End namespace Foam

// ************************************************************************* //


