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

#include "multiSpeciesProgressVariable.H"
#include "addToRunTimeSelectionTable.H"


// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

    defineTypeNameAndDebug(multiSpeciesProgressVariable, 0);

    addToRunTimeSelectionTable
    (
        progressVariable,
        multiSpeciesProgressVariable,
        dictionary
    );

}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::multiSpeciesProgressVariable::multiSpeciesProgressVariable
(
    const PtrList<volScalarField>& Y,
    const PtrList<gasHThermoPhysics>& speciesData,
    const volScalarField& T,
    dictionary dict
)
:
    progressVariable(Y, speciesData, T, dict),
    coeffsDict_(dict.subDict(typeName + "Coeffs")),
    speciesNames_(coeffsDict_.lookup("speciesNames")),
    coefficients_(coeffsDict_.lookup("coefficients"))    
{
    checkIndexes(); 
}    

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::multiSpeciesProgressVariable::~multiSpeciesProgressVariable()
{}


void Foam::multiSpeciesProgressVariable::checkIndexes()
{


//    Info << "checking indexes" << endl;
    
    if(speciesNames_.size() != coefficients_.size()) 
    {
        FatalErrorIn("In function multiSpeciesProgressVariable::checkIndexes(), error in definition of multispecies progress variable")
        << "speciesNames and coefficients arrays must have the same size" << "\t" << speciesNames_.size() << "\t" << coefficients_.size() << abort(FatalError); 
    }


    
    indexes_.setSize(speciesNames_.size(), -1);         
    coeffs_.setSize(speciesNames_.size());
    forAll(Y_, i)
    {       
        for(label k = 0; k < indexes_.size(); k++)
        {
            if(Y_[i].name() == speciesNames_[k])
            {
                indexes_[k] = i; 
            }
        }    
    } 
    
    forAll(coefficients_, i)
    {
        coeffs_[i] = coefficients_[i];
    }
    
    forAll(indexes_, i)
    {
//        Info << "indexes = " << i << ", speciesNames_[i] = " << speciesNames_[i] << endl;
        if(indexes_[i] < 0)
        {
            FatalErrorIn("Species called ") << speciesNames_[i] << " not found in the mechanism" << abort(FatalError); 
        }
    }

//    Info << "checking indexes END" << endl;
       
}

 
