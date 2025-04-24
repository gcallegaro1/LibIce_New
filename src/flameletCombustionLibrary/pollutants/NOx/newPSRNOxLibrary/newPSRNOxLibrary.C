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

#include "newPSRNOxLibrary.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "IFstream.H"
#include "SortableList.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //
// NOxDotNO, NOxDotPV, MaxNOx

namespace Foam
{
    defineTypeNameAndDebug(newPSRNOxLibrary, 0);

    addToRunTimeSelectionTable
    (
        NOxLibrary,
        newPSRNOxLibrary,
        dictionary
    );

    const word newPSRNOxLibrary::NOxDotNOName_ = "NOxDotNO";
    const word newPSRNOxLibrary::NOxDotCName_ = "NOxDotC";
    const word newPSRNOxLibrary::NOxMaxName_ = "NOxMax";

    const wordList newPSRNOxLibrary::variables_ = wordList
    {
        "p", "t", "eqvr", "egr", "c"
    };
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::newPSRNOxLibrary::newPSRNOxLibrary
(
    dictionary dict, const Time& T, const autoPtr<flameletCombustionLibrary>& fLibrary
)
:
    NOxLibrary(dict, T, fLibrary),
    phiEgrBasedFlamelet(dict, T),
    tabulation(dict, false) // Do not read the table yet (backward compatibility)
{
    // Backward compatibility: If inputVariables is not found, overwrite it with the variables_ static member
    if (!tableProperties().found("inputVariables"))
    {
        tableProperties().set("inputVariables", variables_);
    }

    // NOTE: The variable "fields" refers to the PSR tabulation, here I don't want to read all of them
    tableProperties().set
    (
        "fields",
        wordList
        {
            newPSRNOxLibrary::NOxDotCName_,
            newPSRNOxLibrary::NOxDotNOName_,
            newPSRNOxLibrary::NOxMaxName_
        }
    );

    // Now I can read the table
    readTableProperties();
    readFields();

    // Alpha st
    alphaSt_ = tableProperties().lookup<scalar>("alphaSt");


    // ************ Sanity checks ************ //

    // Check consistency of input variables
    if (variables() != newPSRNOxLibrary::variables_)
    {
        FatalErrorIn(typeName + "::" + typeName) << "The input variables of the table must be " << newPSRNOxLibrary::variables_ << " (" << variables() << " was found)" << abort(FatalError);
    }
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::newPSRNOxLibrary::~newPSRNOxLibrary()
{}

// * * * * * * * * * * * * * * Member functions * * * * * * * * * * * * * * //

Foam::volScalarField Foam::newPSRNOxLibrary::NOxSourceFromNOx
(
    const scalar& deltaT,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C, // This is normalizedNOx
    const volScalarField& C2,
    const volScalarField& ChiSt,
    const volScalarField& Tu,
    const volScalarField& p,
    const volScalarField& rho,
    const PtrList<volScalarField>& Y,
    const volScalarField& h,
    volScalarField& Sh
) const
{
    return NOxSource
    (
        deltaT,
        Z,
        Z2,
        C,
        C,
        C2,
        ChiSt,
        Tu,
        p,
        rho,
        Y,
        h,
        Sh,
        false
    );
}

Foam::volScalarField Foam::newPSRNOxLibrary::NOxSourceFromC
(
    const scalar& deltaT,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& ChiSt,
    const volScalarField& Tu,
    const volScalarField& p,
    const volScalarField& rho,
    const volScalarField& normalizedNOx, 
    const PtrList<volScalarField>& Y,
    const volScalarField& h,
    volScalarField& Sh
) const
{
    return NOxSource
    (
        deltaT,
        Z,
        Z2,
        C,
        normalizedNOx,
        C2,
        ChiSt,
        Tu,
        p,
        rho,
        Y,
        h,
        Sh,
        true
    );
}

Foam::volScalarField Foam::newPSRNOxLibrary::NOxSource
(
    const scalar& deltaT,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C, // Variable used to interpolate cDot
    const volScalarField& normalizedNOx, // Integrated progress variable
    const volScalarField& C2,
    const volScalarField& ChiSt,
    const volScalarField& Tu,
    const volScalarField& p,
    const volScalarField& rho,
    const PtrList<volScalarField>& Y,
    const volScalarField& h,
    volScalarField& Sh,
    const bool fromC
) const
{
    // Update alpha, phi, egrStar, and Zst from Z and Egr
    updateZst(Z);

    tmp<volScalarField> tNOxDot
    (
        new volScalarField
        (
            IOobject
            (
                typeName + "::NOxDot",
                Z.time().timeName(),
                Z.time(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            Z.mesh(),
            dimensionedScalar("zero", dimDensity/dimTime, 0.0),
            zeroGradientFvPatchScalarField::typeName
        )
    );
    volScalarField& NOxDot = tNOxDot.ref();
    
    Info << typeName << ": Computing NOx pv source" << endl;
    // Update alpha, phi, egrStar, and Zst from Z and Egr
    updateZst(Z);

    forAll(Z, celli)
    {
        bool completed
        (
            ((1. - C[celli]) < SMALL) // Complete NOx production
        );
        // Skip cells that are completed
        if (completed) {continue;}

        // Interpolate c0, cMin
        scalar NOxMax = 
        interpolate
        (
            scalarList
            {
                p[celli],
                Tu[celli],
                phi()[celli],
                egrStar()[celli],
                0.0 // constant with respect to c
            },
            NOxMaxName_
        );
        
        // Progress variable at beginning and end of time integration
        const scalar pv0 = normalizedNOx[celli];
        scalar pv1 = normalizedNOx[celli];
        scalar initialC = C[celli];
        bool firstIteration = true; // true for first iteration
        
        // Perform time integration to compute the effective source term
        scalar timeLeft = deltaT;
        scalar curDt = min(timeLeft, (1.0*deltaT));
        bool jumped = true; // true for first iteration
        scalar cDot = 0; // progress variable derivative within time step
        std::tuple<int,int> interval = getInterval(initialC, variables_[progressVariable]); // The interval of the progress variable
        
        // NOTE: We call getInterval() only at the beginning of the time integration, 
        // then we update the interval only when we jump to the next interval. There is some issue in 
        // computing the correct interval when we are close to the upper bound (floating point precision)
        // which leads to get stuck in the same interval. This is a temporary fix to avoid this issue.
        
        interval = std::make_tuple // Shift back first interval since we update at first iteration
        (
            max(std::get<0>(interval) - 1, 0),
            std::get<0>(interval)
        );
        while(timeLeft > SMALL)
        {
            // If pv1 has reached maximum value, stop time integration
            if(pv1 >= 1.0)
            {
                pv1 = 1.0;
                break;
            }
            
            if (!jumped)
            { 
                // Do nothing, keep cDot and interval from previous iteration since we are still in the same interval
            }
            else if ((!fromC) or firstIteration) // If computed with C, the interval does not change (C is constant)
            {
                interval = std::make_tuple // Update interval
                (
                    std::get<1>(interval),
                    min(std::get<1>(interval) + 1, cInterval().size() - 1)
                );
                jumped = false; // reset jumped flag
                
                // Interpolate NOxDot
                scalar c0 = cInterval()[std::get<0>(interval)];
                cDot = interpolate
                (
                    scalarList
                    {
                        p[celli],
                        Tu[celli],
                        phi()[celli],
                        egrStar()[celli],
                        c0  // backwards integration
                    },
                    fromC ? NOxDotCName_ : NOxDotNOName_
                );

                firstIteration = false; // reset first iteration flag
            }

            // If cDot is too small, skip
            if (cDot < SMALL)
            {
                break;
            }

            // Try computing next pv
            scalar pv1Star = (pv1 + cDot * curDt);
            
            // Check if we would skip to next c interval, clamp the time-step
            scalar c1 = cInterval()[std::get<1>(interval)];
            if(pv1Star >= c1)
            {
                curDt = (c1 + SMALL - pv1)/cDot;
                jumped = true;
            }

            // Update pv1
            pv1 += cDot * curDt;

            // Update the time left and time step
            timeLeft -= curDt;
            curDt = min(timeLeft, (1.0*deltaT));
        }

        // Avoid overshooting
        pv1 = min(pv1, 1.0);

        NOxDot[celli] = rho.oldTime()[celli]*(pv1 - pv0)*NOxMax/deltaT;

        if(NOxDot[celli] < 0.0)
        {
            NOxDot[celli] = 0.0;
        }
    }

    return tNOxDot;
}

Foam::volScalarField Foam::newPSRNOxLibrary::NOxMax
(
    const scalar& deltaT,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& ChiSt,
    const volScalarField& Tu,
    const volScalarField& p,
    volScalarField& Sh
) const
{
    // Update alpha, phi, egrStar, and Zst from Z and Egr
    updateZst(Z);

    List<const volScalarField*> x;
    x.append(&p);
    x.append(&Tu);
    x.append(&phi());
    x.append(&egrStar());
    x.append(&C);

    tmp<volScalarField> tNOxMax = interpolate
    (
        x,
        NOxMaxName_
    );

    tNOxMax.ref().correctBoundaryConditions();

    return tNOxMax;
}