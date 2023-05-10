/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2013 OpenFOAM Foundation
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

#include "PDFCombustionModel.H"

Foam::autoPtr<Foam::PDFCombustionModel> Foam::PDFCombustionModel::New
(
    dictionary dict,
    const Time& T,
    PtrList<volScalarField>& Y,
    volScalarField& h,
    const volScalarField& Z,
    const volScalarField& rho,
    const psiReactionThermo& thermo,
    const compressible::momentumTransportModel& turbulence,
    const psiReactionThermophysicalTransportModel& thermophysicalTransport,
    multivariateSurfaceInterpolationScheme<scalar>::fieldTable& mvFields,
    label inertIndex
)
{

    const word corrType(dict.lookup("PDFCombustionModelType"));

    Info<< "Selecting PDFCombustionModel type " << corrType << endl;

    dictionaryConstructorTable::iterator cstrIter =
        dictionaryConstructorTablePtr_->find(corrType);

    if (cstrIter == dictionaryConstructorTablePtr_->end())
    {
        FatalIOErrorIn
        (
            "PDFCombustionModel::New(const hhuCombustionThermo&)",
            dict
        )   << "Unknown PDFCombustionModel type "
            << corrType << nl << nl
            << "Valid PDFCombustionModel types are :" << endl
            << dictionaryConstructorTablePtr_->sortedToc()
            << exit(FatalIOError);
    }

    return autoPtr<PDFCombustionModel>(cstrIter()(dict, T, Y, h, Z, rho, thermo, turbulence, thermophysicalTransport, mvFields, inertIndex));

}
