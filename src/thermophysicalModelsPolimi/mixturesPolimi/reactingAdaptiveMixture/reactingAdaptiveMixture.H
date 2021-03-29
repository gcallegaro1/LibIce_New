/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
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

Class
    Foam::reactingAdaptiveMixture

Description
    Foam::reactingAdaptiveMixture

SourceFiles
    reactingAdaptiveMixture.C

\*---------------------------------------------------------------------------*/

#ifndef reactingAdaptiveMixture_H
#define reactingAdaptiveMixture_H

//#include "chemistryReader.H"
#include "chemkinReaderPoli.H"
#include "multiComponentAdaptiveMixture.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class reactingAdaptiveMixture Declaration
\*---------------------------------------------------------------------------*/

class reactingAdaptiveMixture
:
    public autoPtr<chemkinReaderPoli>,
    public multiComponentAdaptiveMixture<chemkinReaderPoli::reactionThermo>,
    public PtrList<chemkinReaderPoli::reaction>
{

public:

    typedef chemkinReaderPoli::reaction reaction;
    typedef chemkinReaderPoli::reactionThermo reactionThermo;
    typedef chemkinReaderPoli::specieElement specieElement;

private:
	
	autoPtr<chemkinReaderPoli> chemkinReaderPoli_;
    // Private member functions

        //- Disallow default bitwise copy construct
        reactingAdaptiveMixture(const reactingAdaptiveMixture&);

        //- Disallow default bitwise assignment
        void operator=(const reactingAdaptiveMixture&);


public:

    // Constructors

        //- Construct from dictionary and mesh
        reactingAdaptiveMixture(const dictionary&, const fvMesh&);


    // Destructor

        virtual ~reactingAdaptiveMixture()
        {}


    // Member functions

        //- Read dictionary
        void read(const dictionary&);

	inline const speciesTable& species() const{

	    return chemkinReaderPoli_().species();
	}
	//- Table of species composition
        inline const HashTable<List<specieElement> >& specieComposition() const
        {
            return chemkinReaderPoli_().specieComposition();
        }
	inline const HashPtrTable<chemkinReaderPoli::reactionThermo>& sThermo() const
        {
            return chemkinReaderPoli_().sThermo();
        }
	inline const DynamicList<List<specieElement> >& dynSpecieComposition() const
        {
            return chemkinReaderPoli_().dynSpecieComposition();
        }


};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
/*
#ifdef NoRepository
#   include "reactingAdaptiveMixture.C"
#endif
*/
#endif

// ************************************************************************* //
