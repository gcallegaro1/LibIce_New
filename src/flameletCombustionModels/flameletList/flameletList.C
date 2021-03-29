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

#include "flameletList.H"
#include "flameletCombustionModel.H"
#include "fvMesh.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


flameletList::flameletList
(
    const label nFlamelets,
    const fvMesh& mesh,
    const scalar& pAv,
    const scalar& dpdtAv,
    const PtrList<autoPtr<scalarDissipationRate> >& sdrs,
    const autoPtr<flameletCombustionLibrary>& fcl
)
:
    PtrList<autoPtr<flameletCombustionModelType> >(nFlamelets),
    nFlamelets_(this->size())
{


    forAll(*this, i)
    {

        Info << "Creating flamelet " << i << endl;

        this->set
        (
            i,
            new autoPtr<flameletCombustionModelType>
            (
                flameletCombustionModelType::New
                (
                    mesh,
                    pAv,
                    dpdtAv,
                    i,
                    sdrs[i],
                    fcl
                )
            )
        );
    }

/*
    PtrList<autoPtr<flameletCombustionModelType> >& flamelets = *this;
    fFlamelets_.setSize(7+3+3+flamelets[0]->outputSpeciesIndexes().size());

    for(label nf = 0; nf < nFlamelets_; nf++)
    {

        label curIndex = 0;
        fFlamelets_.set
        (
            curIndex,
            new interpolationFunctionDerived(flamelets[nf]->zInterp(), flamelets[nf]->virtualFuelZInterp(), 0, 0)
        );
        curIndex++;

        fFlamelets_.set
        (
            curIndex,
            new interpolationFunctionDerived(flamelets[nf]->zInterp(), flamelets[nf]->virtualCOZInterp(), 0, 0)
        );
        curIndex++;

        fFlamelets_.set
        (
            curIndex,
            new interpolationFunctionDerived(flamelets[nf]->zInterp(), flamelets[nf]->virtualCO2ZInterp(), 0, 0)
        );
        curIndex++;

        fFlamelets_.set
        (
            curIndex,
            new interpolationFunctionDerived(flamelets[nf]->zInterp(), flamelets[nf]->virtualH2OZInterp(), 0, 0)
        );
        curIndex++;

        fFlamelets_.set
        (
            curIndex,
            new interpolationFunctionDerived(flamelets[nf]->zInterp(), flamelets[nf]->virtualO2ZInterp(), 0, 0)
        );
        curIndex++;

        fFlamelets_.set
        (
            curIndex,
            new interpolationFunctionDerived(flamelets[nf]->zInterp(), flamelets[nf]->virtualN2ZInterp(), 0, 0)
        );
        curIndex++;

        fFlamelets_.set
        (
            curIndex,
            new interpolationFunctionDerived(flamelets[nf]->zInterp(), flamelets[nf]->sootInterp(), 0, 0)
        );
        curIndex++;

        fFlamelets_.set
        (
            curIndex,
            new interpolationFunctionDerived(flamelets[nf]->zInterp(), flamelets[nf]->nsootInterp(), 0, 0)
        );
        curIndex++;

        fFlamelets_.set
        (
            curIndex,
            new interpolationFunctionDerived(flamelets[nf]->zInterp(), flamelets[nf]->fvInterp(), 0, 0)
        );
        curIndex++;

        fFlamelets_.set
        (
            curIndex,
            new interpolationFunctionDerived(flamelets[nf]->zInterp(), flamelets[nf]->fvInterp(), 0, 0)
        );
        curIndex++;

        fFlamelets_.set
        (
            curIndex,
            new interpolationFunctionDerived(flamelets[nf]->zInterp(), flamelets[nf]->RRNOInterp(), 0, 0)
        );
        curIndex++;

        fFlamelets_.set
        (
            curIndex,
            new interpolationFunctionDerived(flamelets[nf]->zInterp(), flamelets[nf]->RRNO2Interp(), 0, 0)
        );
        curIndex++;

        fFlamelets_.set
        (
            curIndex,
            new interpolationFunctionDerived(flamelets[nf]->zInterp(), flamelets[nf]->RRN2OInterp(), 0, 0)
        );
        curIndex++;

        fFlamelets_.set
        (
            curIndex,
            new interpolationFunctionDerived(flamelets[nf]->zInterp(), flamelets[nf]->zInterp(), 0, 0)
        );
        curIndex++;

        forAll(flamelets[nf]->outputSpeciesIndexes(), oi)
        {
            fFlamelets_.set
            (
                curIndex+oi,
                new interpolationFunctionDerived(flamelets[nf]->zInterp(), flamelets[nf]->YOutputInterp()[oi], 0, 0)
            );
        }

    }
*/


}


}
