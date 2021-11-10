/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011-2013 OpenFOAM Foundation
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

Class
    Foam::fv::IOoptionListNew

Description
    IOoptionListNew

SourceFiles
    IOoptionListNew.C

\*---------------------------------------------------------------------------*/

#ifndef IOoptionListNew_H
#define IOoptionListNew_H

#include "fvOptionList.H"
#include "IOdictionary.H"
#include "autoPtr.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace fv
{

/*---------------------------------------------------------------------------*\
                        Class IOoptionListNew Declaration
\*---------------------------------------------------------------------------*/

class IOoptionListNew
:
    public IOdictionary,
    public optionList
{
private:

    // Private Member Functions

        //- Create IO object if dictionary is present
        IOobject createIOobject(const fvMesh& mesh) const;



public:

    // Constructors
        ClassName("fvOptions");
        

        //- Construct from components with list of field names
        IOoptionListNew(const fvMesh& mesh);
                //- Disallow default bitwise copy construct
        IOoptionListNew(const IOoptionListNew&);
        //- Construct fvOptions and register to datbase if not present
        //  otherwise lookup and return
        static IOoptionListNew& New(const fvMesh& mesh);

        //- Destructor
        virtual ~IOoptionListNew()
        {}


    // Member Functions

        //- Read dictionary
        virtual bool read();
        
       //- Disallow default bitwise assignment
        void operator=(const IOoptionListNew&); 
        
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
