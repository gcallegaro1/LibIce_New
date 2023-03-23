/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2019 OpenFOAM Foundation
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
    Foam::combustionTime

Description
    An abstract class for the time description of combustion in generic domains

SourceFiles
    combustionTime.C

\*---------------------------------------------------------------------------*/

#ifndef combustionTime_H
#define combustionTime_H

#include "Time.H"
#include "IOdictionary.H"
#include "dimensionedScalar.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class combustionTime Declaration
\*---------------------------------------------------------------------------*/

class combustionTime
:
    public Time
{

protected:

    const IOdictionary dict_;       //- Combustion properties dictionary


public:

    //- Runtime type information
    TypeName("combustionTime");


    //- Declare runtime constructor selection table
    declareRunTimeSelectionTable
    (
        autoPtr,
        combustionTime,
        dictionary,
        (
            const word& name,
            const fileName& rootPath,
            const fileName& caseName,
            const fileName& systemName,
            const fileName& constantName,
            const fileName& dictName
        ),
        (name, rootPath, caseName, systemName, constantName, dictName)
    );


    // Constructors

        //- Construct from objectRegistry arguments
        combustionTime
        (
            const word& name,
            const fileName& rootPath,
            const fileName& caseName,
            const fileName& systemName = "system",
            const fileName& constantName = "constant",
            const fileName& dictName = "combustionProperties"
        );


    // Selector

        static autoPtr<combustionTime> New
        (
            const word& name,
            const fileName& rootPath,
            const fileName& caseName,
            const fileName& globalCaseName,
            const fileName& systemName = "system",
            const fileName& constantName = "constant",
            const fileName& dictName = "combustionProperties"
        );


    //- Destructor
    virtual ~combustionTime()
    {}


    // Member Functions


        // Access

            //- Return the combustion properties dictionary
            inline const IOdictionary& combDict() const
            {
                return dict_;
            }
            
            //- Return time unit
            virtual word unit() const = 0;


        // Member Functions overriding the virtual functions in time

            //- Read the control dictionary and set the write controls etc.
            virtual void readDict();


        // Edit

            //- Read the controlDict and set all the parameters
            virtual bool read();

            void setWriteInterval(const scalar& deltaTheta, label outputIndex = 0);

            void setStartTime(const scalar& theta);

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
