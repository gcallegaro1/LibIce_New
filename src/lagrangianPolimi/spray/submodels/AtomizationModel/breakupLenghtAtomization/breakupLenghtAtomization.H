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
    Foam::breakupLenghtAtomization

Description
    Primary Breakup Model for "multizone" spray models



\*---------------------------------------------------------------------------*/

#ifndef breakupLenghtAtomization_H
#define breakupLenghtAtomization_H

#include "AtomizationModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                   Class breakupLenghtAtomization Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class breakupLenghtAtomization
:
    public AtomizationModel<CloudType>
{

    scalar Cbu_; 
    Switch dormantCore_;

public:

    //- Runtime type information
    TypeName("breakupLenghtAtomization");


    // Constructors

        //- Construct from dictionary
        breakupLenghtAtomization(const dictionary& dict, CloudType& cloud);

        //- Construct copy
        breakupLenghtAtomization(const breakupLenghtAtomization<CloudType>& am);

        //- Construct and return a clone
        virtual autoPtr<AtomizationModel<CloudType>> clone() const
        {
            return autoPtr<AtomizationModel<CloudType>>
            (
                new breakupLenghtAtomization<CloudType>(*this)
            );
        }


    //- Destructor
    virtual ~breakupLenghtAtomization();


    // Member Functions

        //- Initial value of liquidCore
        virtual scalar initLiquidCore() const;

        //- Flag to indicate if chi needs to be calculated
        virtual bool calcChi() const;

        virtual void update
        (
            const scalar dt,
            scalar& d,
            scalar& liquidCore,
            scalar& tc,
            const scalar rho,
            const scalar mu,
            const scalar sigma,
            const scalar volFlowRate,
            const scalar rhoAv,
            const scalar Urel,
            const vector& pos,
            const vector& injectionPos,
            const scalar& dInj,
            const vector& injectorDirection,
            const scalar& injectorOuterAngle,
            const scalar pAmbient,
            const scalar chi,
            Random& rndGen,
            const scalar rhoAmbient,
            const scalar muAmbient,
            const scalar d0,
            const scalar magU0,
            const scalar age,
            const vector& Udrop
        ) const;

        bool dormantCore() const  
        {
            return dormantCore_;
        }

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "breakupLenghtAtomization.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
