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

Namespace


Description




Description


SourceFiles
    getVirtualSpeciesComposition.C

\*---------------------------------------------------------------------------*/

#include "definedPSRTableFunctions.H"


namespace Foam
{

/*
    void getClosestIndexes
    (
        label& lo,
        label& hi,
        scalar x,
        const scalarField& xOld,
        scalar vMin,
        scalar vMax
    )
    {
        label n = xOld.size();

        lo = 0;
        for (lo=0; lo<n && xOld[lo]>x; ++lo)
        {}

        label low = lo;
        if (low < n)
        {
            for (label i=low; i<n; ++i)
            {
                if (xOld[i] > xOld[lo] && xOld[i] <= x)
                {
                    lo = i;
                }
            }
        }

        hi = 0;
        for (hi=0; hi<n && xOld[hi]<x; ++hi)
        {}

        label high = hi;
        if (high < n)
        {
            for (label i=high; i<n; ++i)
            {
                if (xOld[i] < xOld[hi] && xOld[i] >= x)
                {
                    hi = i;
                }
            }
        }

    }
*/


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


        if(x < vMin + SMALL)
        {
            iPrev = 0;
            iNext = 0;
            return;
        }

        if(x > vMax - SMALL)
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

        label iBack = max(0, iClosest - 1);
        label iFor = min(iClosest + 1, vX.size()-1);

        if
        (
            mag(vX[iFor] - x) < VSMALL
        )
        {
            iPrev = iFor;
            iNext = iFor;
            return;
        }

        if
        (
            mag(vX[iBack] - x) < VSMALL
        )
        {
            iPrev = iBack;
            iNext = iBack;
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
//            Info << "getClosestIndexes::3, vX[iCurr] = " << vX[iClosest] << ", vX[max(iCurr-1, 0)] = " << vX[max(iClosest-1, 0)] << endl;
            iNext = iClosest;
            iPrev = max(iClosest-1, 0);
            return;
        }

        FatalErrorIn("Cannot handle table data, entry value: x = ")
                    << x << ", min = " << vMin << ", max = " << vMax << abort(FatalError);


    }

    label getTableFullIndex
    (
        label pIndex,
        label tIndex,
        label zIndex,
        label cIndex,
        label nTIntervals,
        label nZIntervals,
        label cSize
    )
    {

        label fullI =   pIndex * (nTIntervals) * (nZIntervals) * (cSize) +
                        tIndex * (nZIntervals) * (cSize)  +
                        zIndex * (cSize) +
                        cIndex;

        return fullI;

    }

    label getADFTableFullIndex
    (
        label pIndex,
        label tIndex,
        label chiIndex,
        label zIndex,
        label z2Index,
        label cIndex,
        label nTIntervals,
        label nChiIntervals,
        label nZIntervals,
        label nZ2Intervals,
        label nCIntervals
    ) 
    {
        
        label fullI =   pIndex *   (nTIntervals) *  (nChiIntervals) * (nZIntervals) * (nZ2Intervals) *  (nCIntervals)  +
                        tIndex *   (nChiIntervals) * (nZIntervals) * (nZ2Intervals) *  (nCIntervals)  +
                        chiIndex * (nZIntervals) * (nZ2Intervals) *  (nCIntervals)  +
                        zIndex *   (nCIntervals) *  (nZ2Intervals) +
                        z2Index *  (nCIntervals) +
                        cIndex ;

        return fullI;

    }

    /*
    label getADFTableFullIndex
    (
        label pIndex,
        label tIndex,
        label chiIndex,
        label zIndex,
        label cIndex,
        label nTIntervals,
        label nChiIntervals,
        label nZIntervals,
        label cSize
    )
    {
        
        //return cIndex + cSize*(zIndex+nZIntervals*(tIndex + nTIntervals*pIndex));

        label fullI =   pIndex *   (nTIntervals) *  (nChiIntervals) * (nZIntervals) *  (cSize)  +
                        tIndex *   (nChiIntervals) * (nZIntervals) *  (cSize)  +
                        chiIndex * (nZIntervals) *  (cSize)  +
                        zIndex *   (cSize) +
                        cIndex ;
                        
        return fullI;

    }
    */


}
