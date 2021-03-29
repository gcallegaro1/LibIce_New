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
#include "simpleMatrix.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


namespace Foam
{
namespace regionModels
{
namespace flameletCombustionModels
{


void TRIF::updateChemicalCompositionVirtualFuel
(
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& alphaField,
    const volScalarField& betaField,
    PtrList<volScalarField>& YCFD,
    PtrList<volScalarField>& YoutputCFD,
    const volScalarField& XSt,
    volScalarField& sootCFD,
    volScalarField& nsootCFD,
    volScalarField& fvCFD,
    const wordList& speciesToIntegrate,
    const word& fuelName,
    const scalar& cFuel,
    const scalar& hFuel,
    const scalar& oFuel,
    const scalar& nFuel,
    const scalar& stoichiometricMixtureFraction
)
{

    return updateChemicalCompositionParallelVirtualFuel
    (
        Z, Z2, alphaField, betaField, YCFD, YoutputCFD, XSt, sootCFD, nsootCFD, fvCFD,
        speciesToIntegrate, fuelName, cFuel, hFuel, oFuel, nFuel, stoichiometricMixtureFraction
    );

}



scalarField TRIF::computePureMixingSolution
(
    const scalar& Z,
    const bool& virtualFuel,
    const label CFDYsize
) const
{

    scalarField unburnedComposition(CFDYsize, 0.0);

    if(!virtualFuel)
    {

        forAll(unburnedComposition, ns)
        {
            unburnedComposition[ns] =
                                        Y0air_[ns] //Y()[ns].boundaryField()[airInletIndex_][0]
                                        +
                                        Z
                                        *
                                        (
                                            Y0fuel_[ns] //Y()[ns].boundaryField()[fuelInletIndex_][0]
                                            -
                                            Y0air_[ns] //Y()[ns].boundaryField()[airInletIndex_][0]
                                        );
        }
    }
    else
    {

                unburnedComposition[fuelIndexCFD_] = Y0air_[fuelIndex_] + Z * ( Y0fuel_[fuelIndex_]  - Y0air_[fuelIndex_] );
                unburnedComposition[co2IndexCFD_] = Y0air_[co2Index_] + Z * ( Y0fuel_[co2Index_]  - Y0air_[co2Index_] );
                unburnedComposition[h2oIndexCFD_] = Y0air_[h2oIndex_] + Z * ( Y0fuel_[h2oIndex_]  - Y0air_[h2oIndex_] );
                unburnedComposition[o2IndexCFD_] = Y0air_[o2Index_] + Z * ( Y0fuel_[o2Index_]  - Y0air_[o2Index_] );
                unburnedComposition[n2IndexCFD_] = Y0air_[n2Index_] + Z * ( Y0fuel_[n2Index_]  - Y0air_[n2Index_] );
                unburnedComposition[coIndexCFD_] = Y0air_[coIndex_] + Z * ( Y0fuel_[coIndex_]  - Y0air_[coIndex_] );
                unburnedComposition[h2IndexCFD_] = Y0air_[h2Index_] + Z * ( Y0fuel_[h2Index_]  - Y0air_[h2Index_] );


    }

    return unburnedComposition;

}



} // End namespace surfaceFilmModels
} // End namespace regionModels
} // End namespace Foam

// ************************************************************************* //

