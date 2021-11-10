/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 1991-2005 OpenCFD Ltd.
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM; if not, write to the Free Software Foundation,
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

Description

\*---------------------------------------------------------------------------*/
#include "error.H"
#include "constantLinearGeneratorModel.H"
#include "runTimeSelectionTables.H"
#include "addToRunTimeSelectionTable.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


namespace Foam
{

defineTypeNameAndDebug(constantLinearGeneratorModel, 0);
addToRunTimeSelectionTable(linearGeneratorModel, constantLinearGeneratorModel, dictionary);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

constantLinearGeneratorModel::constantLinearGeneratorModel
(
    const dictionary& dict
)
:
    linearGeneratorModel(dict),
    coeffsDict_(dict.subDict("freePiston").subDict(typeName + "Data")),
    Cgf_(readScalar(coeffsDict_.lookup("Cgf")))

{
    Info << "constructing WiebeQ" << endl;
}

// * * * * * * * * * * * * * * * * Destructor    * * * * * * * * * * * * * * //

constantLinearGeneratorModel::~constantLinearGeneratorModel()
{}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

scalar constantLinearGeneratorModel::FGen(scalar pistonVel, scalar time) const
{
    return -Cgf_*pistonVel;
}



} // End namespace Foam

// ************************************************************************* //
