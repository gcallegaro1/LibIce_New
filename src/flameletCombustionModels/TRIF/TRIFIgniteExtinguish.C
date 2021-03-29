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
#include "zeroGradientFvPatchFields.H"
#include "fixedGradientFvPatchFields.H"
#include "fixedValueFvPatchFields.H"
#include "pdfFunctions.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace regionModels
{
namespace flameletCombustionModels
{

void TRIF::ignite()
{

    volScalarField& hs = thermo().he();

    Info << "Igniting flamelet at Tu = " << min(Tu_).value() << ", p = " << p_[0] << endl;
    Info << "Before ignition, max T = " << max(thermo_.T()).value() << ", min T = " << min(thermo_.T()).value()
            << ", max c = " << max(c_).value()  << endl;


/*
    forAll(Ypar_, kk)
    {
        Info << "COM before ignition, " << Y_[kk].name() << ", min = " << min(Y_[kk].internalField()) << ", max = " << max(Y_[kk].internalField())  << endl;
        Info << "PAR before ignition, " << Y_[kk].name() << ", min = " << min(Ypar_[kk]) << ", max = " << max(Ypar_[kk])  << endl;
    }
*/

    //#include "createFieldsForTabulation.H"

    normalizedC_ = 1.0;

    volScalarField c0L = fcl_->c0(regionMesh().time().deltaTValue(), zForLibrary_, z2ForLibrary_, normalizedC_, c2ForLibrary_, chiForLibrary_, Tu_, p_, shSourceForLibrary_);

    volScalarField::Internal& c0Li = c0L;
    volScalarField::Internal& c0i = c0_;
    c0Li = c0i;

    volScalarField::Boundary& bco = c0_.boundaryFieldRef();

    forAll(c0_.boundaryField(), patchi)
    {
        forAll(c0_.boundaryField()[patchi], facei)
        {
            bco[patchi][facei] = c0L.boundaryField()[patchi][facei];
        }
    }

    volScalarField cMaxL = fcl_->cMax(regionMesh().time().deltaTValue(), zForLibrary_, z2ForLibrary_, normalizedC_, c2ForLibrary_, chiForLibrary_, Tu_, p_, shSourceForLibrary_);

    volScalarField::Internal& cMaxLi = cMaxL;
    volScalarField::Internal& cMaxi = cMax_;
    cMaxi = cMaxLi;
    volScalarField::Boundary& bcMax = cMax_.boundaryFieldRef();

    forAll(cMax_.boundaryField(), patchi)
    {
        forAll(cMax_.boundaryField()[patchi], facei)
        {
             bcMax[patchi][facei] = cMaxL.boundaryField()[patchi][facei];
        }
    }

    if(!fcl_->useNormalizedC())
    {
        c_ = cMax_-c0_;

        volScalarField::Boundary& bc = c_.boundaryFieldRef();

        forAll(c_.boundaryField(), patchi)
        {
            forAll(c_.boundaryField()[patchi], facei)
            {
                bc[patchi][facei] = (cMax_.boundaryField()[patchi][facei]-c0_.boundaryField()[patchi][facei]);
            }
        }

    }
    else
    {
        c_ = 1.0;

        volScalarField::Boundary& bc = c_.boundaryFieldRef();

        forAll(c_.boundaryField(), patchi)
        {
            forAll(c_.boundaryField()[patchi], facei)
            {
                bc[patchi][facei] = 1.0;
            }
        }

        normalizedC_ = c_;

        volScalarField::Boundary& bnormalizedC = normalizedC_.boundaryFieldRef();


        forAll(c_.boundaryField(), patchi)
        {
            forAll(c_.boundaryField()[patchi], facei)
            {
                bnormalizedC[patchi][facei] = 1.0;
            }
        }

    }

    /*
    normalizedC_.write();
    c0_.write();
    cMax_.write();
    c_.write();
    */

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

    virtualFuelZ_ == Y_[fuelIndex_];
    virtualO2Z_ == Y_[o2Index_];
    virtualCO2Z_ == Y_[co2Index_];
    virtualCOZ_ == Y_[coIndex_];
    virtualH2OZ_ == Y_[h2oIndex_];
    virtualN2Z_ == Y_[n2Index_];
    virtualH2Z_ == Y_[h2Index_];

    updateHHu();

    hs.correctBoundaryConditions();

    updateParallelVectors();
    updateInterpolationVectors();

    computedVirtualSpeciesDistribution_ = false;

    Info << "After ignition, max T = " << max(thermo_.T()).value() << ", min T = " << min(thermo_.T()).value() << endl;
    Info << "After ignition, max T = " << max(thermo_.T()).value() << ", min T = " << max(thermo_.T()).value()
            << ", max c = " << max(c_)  << endl;


/*
    forAll(Ypar_, kk)
    {
        Info << "COM after ignition, " << Y_[kk].name() << ", min = " << min(Y_[kk].internalField()) << ", max = " << max(Y_[kk].internalField())  << endl;
        Info << "PAR after ignition, " << Y_[kk].name() << ", min = " << min(Ypar_[kk]) << ", max = " << max(Ypar_[kk])  << endl;
    }
*/

}

void TRIF::extinguish()
{

    volScalarField& hs = thermo().he();

    Info << "Extinguishing flamelet at max T = " << max(thermo_.T()).value() << ", p = " << p_[0] << endl;

    //#include "createFieldsForTabulation.H"

    normalizedC_ = 0.0;

    volScalarField c0L = fcl_->c0(regionMesh().time().deltaTValue(), zForLibrary_, z2ForLibrary_, normalizedC_, c2ForLibrary_, chiForLibrary_, Tu_, p_, shSourceForLibrary_);

    volScalarField::Internal& c0Li = c0L;
    volScalarField::Internal& c0i = c0_;
    c0i = c0Li;
    volScalarField::Boundary& bco0 = c0_.boundaryFieldRef();

    forAll(c0_.boundaryField(), patchi)
    {
        forAll(c0_.boundaryField()[patchi], facei)
        {
            bco0[patchi][facei] = c0L.boundaryField()[patchi][facei];
        }
    }

    volScalarField cMaxL = fcl_->cMax(regionMesh().time().deltaTValue(), zForLibrary_, z2ForLibrary_, normalizedC_, c2ForLibrary_, chiForLibrary_, Tu_, p_, shSourceForLibrary_);

    volScalarField::Internal& cMaxLi = cMaxL;
    volScalarField::Internal& cMaxi = cMax_;
    cMaxi = cMaxLi;
    volScalarField::Boundary& bcMax = cMax_.boundaryFieldRef();

    forAll(cMax_.boundaryField(), patchi)
    {
        forAll(cMax_.boundaryField()[patchi], facei)
        {
            bcMax[patchi][facei] = cMaxL.boundaryField()[patchi][facei];
        }
    }

    if(!fcl_->useNormalizedC())
    {

        c_ = 0;

        volScalarField::Boundary& bc = c_.boundaryFieldRef();

        forAll(c_.boundaryField(), patchi)
        {
            forAll(c_.boundaryField()[patchi], facei)
            {
                bc[patchi][facei] = 0.0;
            }
        }

    }
    else
    {
        c_ = 0.0;

        volScalarField::Boundary& bc = c_.boundaryFieldRef();

        forAll(c_.boundaryField(), patchi)
        {
            forAll(c_.boundaryField()[patchi], facei)
            {
                bc[patchi][facei] = 0.0;
            }
        }

        normalizedC_ = c_;
        volScalarField::Boundary& bnormalizedC = normalizedC_.boundaryFieldRef();

        forAll(c_.boundaryField(), patchi)
        {
            forAll(c_.boundaryField()[patchi], facei)
            {
                bnormalizedC[patchi][facei] = 0.0;
            }
        }

    }

    normalizedC_.write();
    c0_.write();
    cMax_.write();
    c_.write();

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

    updateHHu();

    hs.correctBoundaryConditions();

    virtualFuelZ_ == Y_[fuelIndex_];
    virtualO2Z_ == Y_[o2Index_];
    virtualCO2Z_ == Y_[co2Index_];
    virtualCOZ_ == Y_[coIndex_];
    virtualH2OZ_ == Y_[h2oIndex_];
    virtualN2Z_ == Y_[n2Index_];
    virtualH2Z_ == Y_[h2Index_];


    updateParallelVectors();
    updateInterpolationVectors();

    computedVirtualSpeciesDistribution_ = false;

    Info << "After extinction, max T = " << max(thermo_.T()).value() << ", min T = " << min(thermo_.T()).value() << endl;

}


}
}
}
