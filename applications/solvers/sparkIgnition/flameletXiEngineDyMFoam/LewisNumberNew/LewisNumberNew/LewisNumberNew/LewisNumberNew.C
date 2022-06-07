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

#include "error.H"

#include "LewisNumberNew.H"
#include "volFields.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(LewisNumberNew, 0);
    defineRunTimeSelectionTable(LewisNumberNew, dictionary);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::LewisNumberNew::LewisNumberNew
(
    const dictionary& dict,
	const dictionary& thermoDict
)
:
    dict_(dict),
	thermoDict_(thermoDict),

	LewisNumbDict_(dict_.subDict("LewisNumber")),
	fuelType_(dict_.lookup("fuel")),
	n_(0.0),
	m_(0.0), 

	fuelMolWeight_(0.0),
	O2MolWeight_(readScalar(thermoDict_.subDict("O2").subDict("specie").lookup("molWeight"))),
	N2MolWeight_(readScalar(thermoDict_.subDict("N2").subDict("specie").lookup("molWeight"))),

	Le_(1.0)
{
    if (!(fuelType_.match("Propane")) && !(fuelType_.match("Acetylene")) && !(fuelType_.match("IsoOctane")) && !(fuelType_.match("Methane")))
    {
        FatalErrorIn("LewisNumberNew::LewisNumberNew(const dictionary&, const dictionary&, const volVectorField&, const volScalarField&, ..., const volScalarField&)")
            << "Unknown fuelType "
            << fuelType_ << nl << nl
            << "Valid fuelTypes are:" << nl
            << "Propane" << nl
	    	<< "Acetylene" << nl
	    	<< "IsoOctane" << nl
	    	<< "Methane"
            << abort(FatalError);
    }

    Info<< "Selected fuelType: " << fuelType_ << endl;

	if (fuelType_.match("Propane"))
	{
		fuelMolWeight_ = readScalar(thermoDict_.subDict("C3H8").subDict("specie").lookup("molWeight"));
	}
	else if (fuelType_.match("Acetylene"))
	{
		fuelMolWeight_ = readScalar(thermoDict_.subDict("C2H2").subDict("specie").lookup("molWeight"));
	}
	else if (fuelType_.match("IsoOctane"))
	{
		fuelMolWeight_ = readScalar(thermoDict_.subDict("IC8H18").subDict("specie").lookup("molWeight"));
	}
	else if (fuelType_.match("Methane"))
	{
		fuelMolWeight_ = readScalar(thermoDict_.subDict("CH4").subDict("specie").lookup("molWeight"));
	}
	
	Info << "Foam::LewisNumberNew::LewisNumberNew::fuelMolWeight_ = " << fuelMolWeight_ << endl;
	
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::LewisNumberNew::~LewisNumberNew()
{}


// ************************************************************************* //
