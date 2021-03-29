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

#include "flameletCombustionLibraryFunctions.H"
#include "IFstream.H"
#include "SortableList.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

    void getClosestIndexes
    (
        label& iPrev,
        label& iNext,
        scalar x,
        const scalarField& vX,
        scalar vMin,
        scalar vMax
    ) 
    {

        if(x <= vMin)
        {
            iPrev = 0;
            iNext = 0;
            return;
        }

        if(x >= vMax)
        {
            iPrev = vX.size()-1;
            iNext = vX.size()-1;
            return;
        }

        label lastLabel = -1;
        label closestLabel = vX.size()/2;
        label back = 0;
        label front = vX.size();

        do
        {
            if(x > vX[closestLabel])
            {
                back = closestLabel;
                lastLabel = closestLabel;
                closestLabel = 0.5 * (back + front);
            }
            else
            {
                front = closestLabel;
                lastLabel = closestLabel;
                closestLabel = 0.5 * (back + front);
            }
        }while(closestLabel != lastLabel);


        label iClosest = closestLabel;

        if
        (
            mag(vX[iClosest] - x) < VSMALL
        )
        {
            iPrev = iClosest;
            iNext = iClosest;
            return;
        }

        if
        (
            vX[iClosest] < x
            &&
            vX[min(iClosest+1, vX.size()-1)] >= x
        )
        {
            iPrev = iClosest;
            iNext = min(iClosest+1, vX.size()-1);
            return;
        }

        if
        (
            vX[iClosest] > x
            &&
            vX[max(iClosest-1, 0)] < x
        )
        {
            iNext = iClosest;
            iPrev = max(iClosest-1, 0);
            return;
        }

        FatalErrorIn("Cannot handle table data, entry value: x = ")
                    << x << ", min = " << vMin << ", max = " << vMax << abort(FatalError);

    }

    label binarySearch
    (
        const scalarField& vec, label start, label end, const scalar& key
    ) 
    {

        label middle = start + ((end - start) / 2);

        if(vec[middle] == key)
        {
            return middle;
        }
        else if(vec[middle] > key)
        {
            return binarySearch(vec, start, middle - 1, key);
        }

        return binarySearch(vec, middle + 1, end, key);
    }


    void whichADFProc
    (
        const volScalarField& p, 
        const volScalarField& T, 
        labelList& procIndex,
        const Field<scalarField>& procPValuesForInterpolation,    
        const Field<scalarField>& procTValuesForInterpolation    
    ) 
    {

        procIndex.setSize(p.size(), -1);

        forAll(p, celli)
        {
            label curPIndex = -1;
            label curTIndex = -1;

            label pIntervalSize = procPValuesForInterpolation.size();
            label tIntervalSize = procTValuesForInterpolation.size();

            if(p[celli] < procPValuesForInterpolation[0][0])
            {
                curPIndex = 0;
            }
            else if(p[celli] > procPValuesForInterpolation[procPValuesForInterpolation.size()-1][procPValuesForInterpolation[procPValuesForInterpolation.size()-1].size()-1])
            {
                curPIndex = procPValuesForInterpolation.size()-1;
            }
            else
            {
                label foundProc = false;
                for(label pi = 0; pi < pIntervalSize; pi++)
                {
                    label curPSize = procPValuesForInterpolation[pi].size();
                    if
                    (
                        p[celli] >= procPValuesForInterpolation[pi][0]
                        &&
                        p[celli] <= procPValuesForInterpolation[pi][curPSize-1]
                        &&
                        !foundProc
                    )
                    {
                        curPIndex = pi;
                        foundProc = true;
                    }
                }
            }


            if(T[celli] < procTValuesForInterpolation[0][0])
            {
                curTIndex = 0;
            }
            else if(T[celli] > procTValuesForInterpolation[procTValuesForInterpolation.size()-1][procTValuesForInterpolation[procTValuesForInterpolation.size()-1].size()-1])
            {
                curTIndex = procTValuesForInterpolation.size()-1;
            }
            else
            {
                label foundProc = false;
                for(label ti = 0; ti < tIntervalSize; ti++)
                {
                    label curTSize = procTValuesForInterpolation[ti].size();
                    if
                    (
                        T[celli] >= procTValuesForInterpolation[ti][0]
                        &&
                        T[celli] <= procTValuesForInterpolation[ti][curTSize-1]
                        &&
                        !foundProc
                    )
                    {
                        curTIndex = ti;
                        foundProc = true;
                    }
                }
            }

            if(curPIndex == -1 || curTIndex == -1)
            {
                FatalErrorIn
                (
                    "Foam::ADFParallelflameletLibrary::whichProc const"
                )   << "curPIndex = " << curPIndex
                    << ", curTIndex = " << curTIndex
                    << abort(FatalError);
            }

            procIndex[celli] = curPIndex * procTValuesForInterpolation.size() + curTIndex;

        }

    }

}

