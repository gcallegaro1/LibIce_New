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

Class
    Foam::flameletCombustionLibrary::phiEgrBasedFlameletsFlameletLibrary

Description
    Viratual base for phi-egr based flamelet libraries. This defines methods to 
    compute phi and EGR based on composition

SourceFiles
    phiEgrBasedFlameletsFlameletLibrary.C

\*---------------------------------------------------------------------------*/

#ifndef phiEgrBasedFlameletsFlameletLibrary_H
#define phiEgrBasedFlameletsFlameletLibrary_H

#include "flameletCombustionLibrary.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


class phiEgrBasedFlameletsFlameletLibrary
:
    public flameletCombustionLibrary
{

private:
        // Fields of local mixture properties
        mutable volScalarField alpha_;
        mutable volScalarField phi_;
        mutable volScalarField Zst_;
        mutable volScalarField egrStar_;

        //- Construct as copy (not implemented)
        phiEgrBasedFlameletsFlameletLibrary(const phiEgrBasedFlameletsFlameletLibrary&);

        void operator=(const phiEgrBasedFlameletsFlameletLibrary&);
        
protected:
        word egrFieldName_;         //- Name of the EGR field
        scalar alphaSt_;                   //- Stoich AFR
    
        virtual void updateZst(const volScalarField&) const;

public:

    //- Runtime type information
    TypeName("phiEgrBasedFlameletsFlameletLibrary");

    // Constructors

        //- Construct from dictionary and time
        phiEgrBasedFlameletsFlameletLibrary
        (
            dictionary dict, const Time& T
        );

    //- Destructor
    ~phiEgrBasedFlameletsFlameletLibrary();

    inline scalar alphaSt() const
    {
        return alphaSt_;
    }

    inline const volScalarField& alpha() const
    {
        return alpha_;
    }

    inline const volScalarField& phi() const
    {
        return phi_;
    }

    inline const volScalarField& Zst() const
    {
        return Zst_;
    }

    inline const volScalarField& egrStar() const
    {
        return egrStar_;
    }

    virtual scalar stoichiometricMixtureFraction() const
    {
        // NOTE: keeping for compatibility, but this is correct only without EGR. 
        // Here I return the Zst of the tabulation is computed at 0% EGR
        WarningInFunction << "Stoichiometric mixture fraction is EGR dependent, this should not be accessed with " << typeName << " flamelet model" << endl;
        
        return 1.0 / (alphaSt() + 1.0);
    }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
