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

\*---------------------------------------------------------------------------*/

#include "reactingAdaptiveMixture.H"
#include "fvMesh.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

reactingAdaptiveMixture::reactingAdaptiveMixture
(
    const dictionary& thermoDict,
    const fvMesh& mesh
)
:
    autoPtr<chemkinReaderPoli>(new chemkinReaderPoli(thermoDict)),
    multiComponentAdaptiveMixture<chemkinReaderPoli::reactionThermo>
    (
        thermoDict,
	autoPtr<chemkinReaderPoli>::operator()().species(),
	autoPtr<chemkinReaderPoli>::operator()().sThermo(),
        //autoPtr<chemistryReader>::operator()().species(),
        //autoPtr<chemistryReader>::operator()().sThermo(),
        mesh
    ),
    PtrList<chemkinReaderPoli::reaction>
    (
        autoPtr<chemkinReaderPoli>::operator()().reactions(), species_
    ),
    chemkinReaderPoli_(autoPtr<chemkinReaderPoli>::operator->())
    //chemkinReader_(thermoDict)
{

}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void reactingAdaptiveMixture::read(const dictionary& thermoDict)
{}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
