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
#include "zeroGradientFvPatchFields.H"

#include "simpleMatrix.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


namespace Foam
{
namespace regionModels
{
namespace flameletCombustionModels
{

void RIF::updateChemicalCompositionVirtualFuel
(
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& alphaField,
    const volScalarField& betaField,
    PtrList<volScalarField>& YCFD,
    PtrList<volScalarField>& Youtput,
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

    updateChemicalCompositionParallelVirtualFuel
    (
        Z,
        Z2,
        alphaField,
        betaField,
        YCFD,
        Youtput,
        XSt,
        sootCFD,
        nsootCFD,
        fvCFD,
        speciesToIntegrate,
        fuelName,
        cFuel,
        hFuel,
        oFuel,
        nFuel,
        stoichiometricMixtureFraction
    );

}


} // End namespace surfaceFilmModels
} // End namespace regionModels
} // End namespace Foam

// ************************************************************************* //

