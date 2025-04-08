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

#include "newDefinedPSRflameletLibrary.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

    defineTypeNameAndDebug(newDefinedPSRflameletLibrary, 0);

    addToRunTimeSelectionTable
    (
        flameletCombustionLibrary,
        newDefinedPSRflameletLibrary,
        dictionary
    );

    const word newDefinedPSRflameletLibrary::c0Name_ = "cMin";
    const word newDefinedPSRflameletLibrary::cMaxName_ = "cMax";
    const word newDefinedPSRflameletLibrary::cDotName_ = "cDot";
    const word newDefinedPSRflameletLibrary::ignDelayName_ = "tauDly";
    const word newDefinedPSRflameletLibrary::CFIgnDelayName_ = "ITau";
    const word newDefinedPSRflameletLibrary::pvTimeName_ = "pvTime";

    const wordList newDefinedPSRflameletLibrary::VirtualSpecies_ = wordList
    {
        "virtualSpecies" + Foam::name(virtualIndexing::fuel),  // fuel
        "virtualSpecies" + Foam::name(virtualIndexing::CO2),   // CO2
        "virtualSpecies" + Foam::name(virtualIndexing::H2O),   // H2O
        "virtualSpecies" + Foam::name(virtualIndexing::O2),    // O2
        "virtualSpecies" + Foam::name(virtualIndexing::N2),    // N2
        "virtualSpecies" + Foam::name(virtualIndexing::CO),    // CO
        "virtualSpecies" + Foam::name(virtualIndexing::H2)     // H2
    };

    const wordList newDefinedPSRflameletLibrary::variables_ = wordList
    {
        "p", "t", "eqvr", "egr", "c"
    };
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::newDefinedPSRflameletLibrary::newDefinedPSRflameletLibrary
(
    dictionary dict, const Time& T
)
:
    flameletCombustionLibrary(dict, T),
    phiEgrBasedFlamelet(dict, T),
    tabulation(dict, false), // Do not read the table yet (backward compatibility)
    
    assumeMixingLine_(tableProperties().lookup("assumeMixingLine")),
    includeFuelEvaporation_(false),
    TFuelMixingLine_(300.),
    
    outputSpecies_(tableProperties().lookup<wordList>("outputSpecies")),
    outputSpeciesW_(tableProperties().lookup<scalarList>("outputSpeciesW")),

    equivMaxForLibrary_(dict_.lookup<scalar>("equivMaxForLibrary")),
    equivMinForLibrary_(dict_.lookup<scalar>("equivMinForLibrary")),
    
    pvSourceFromTime_(dict_.lookup<Switch>("pvSourceFromTime")),

    ATOL_(dict_.lookup<scalar>("ATOL"))
{
    // Output species names
    forAll(outputSpecies_, i)
    {
        outputSpeciesNames_.append("outputSpecies" + outputSpecies_[i]);
    }

    // Backward compatibility: If inputVariables is not found, overwrite it with the variables_ static member
    if (!tableProperties().found("inputVariables"))
    {
        tableProperties().set("inputVariables", variables_);
    }
    // Backward compatibility: If output fields is not found, overwrite it with what is expected
    if (!tableProperties().found("fields"))
    {
        wordList fields = VirtualSpecies_;
        fields.append(outputSpeciesNames_);
        fields.append(c0Name_);
        fields.append(cMaxName_);
        fields.append(cDotName_);
        fields.append(ignDelayName_);
        fields.append(CFIgnDelayName_);
        tableProperties().set("fields",fields);
    }

    // Read the table
    readTableProperties();
    readFields();

    // Alpha st
    alphaSt_ = tableProperties().lookup<scalar>("alphaSt");
    
    // Mixing line
    if (assumeMixingLine_)
    {
        Info << "Assuming mixing line" << endl;
        TFuelMixingLine_ = tableProperties().lookup<scalar>("TFuelMixingLine");
        includeFuelEvaporation_ = tableProperties().lookup<Switch>("includeFuelEvaporation");
    
        Info << "TFuelMixingLine: " << TFuelMixingLine_ << endl;
        Info << "Include fuel evaporation: " << includeFuelEvaporation_ << endl;
    }

    // Limit T range
    tMinForLibrary_ = dict_.lookup<scalar>("tMinForLibrary");
    tMaxForLibrary_ = dict_.lookup<scalar>("tMaxForLibrary");

    // ************ Sanity checks ************ //

    // Check consistency of input variables
    if (variables() != newDefinedPSRflameletLibrary::variables_)
    {
        FatalErrorIn(typeName + "::" + typeName) << "The input variables of the table must be " << newDefinedPSRflameletLibrary::variables_ << " (" << variables() << " was found)" << abort(FatalError);
    }

    // Check consistency of output fields
    wordList fields = VirtualSpecies_;
    fields.append(outputSpeciesNames_);
    fields.append(c0Name_);
    fields.append(cMaxName_);
    fields.append(cDotName_);
    fields.append(ignDelayName_);
    fields.append(CFIgnDelayName_);
    forAllConstIter(wordList, fields, field)
    {
        if (!data().found(*field))
        {
            FatalErrorIn(typeName + "::" + typeName) << "Field " << *field << " not found in the table." << abort(FatalError);
        }
    }
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::newDefinedPSRflameletLibrary::~newDefinedPSRflameletLibrary()
{}

// * * * * * * * * * * * * * * Member functions * * * * * * * * * * * * * * //

void Foam::newDefinedPSRflameletLibrary::updateComposition
(
    PtrList<volScalarField>& Y,
    PtrList<volScalarField>& Youtput,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& ChiSt,
    const volScalarField& Tu,
    const volScalarField& p
) const
{
    // Update alpha, phi, egrStar, and Zst from Z and Egr
    updateZst(Z);

    wordList fields = VirtualSpecies_;
    fields.append(outputSpeciesNames_);

    // Update cell values
    forAll(Z, celli)
    {
        const scalarList interpData = interpolate
        (
            scalarList
            {
                p[celli], 
                Tu[celli],
                phi()[celli], 
                egrStar()[celli], 
                C[celli]
            },
            fields
        );

        // Virtual species
        Y[fuelIndexes_[0]][celli] = interpData[virtualIndexing::fuel];
        Y[o2Index_][celli] = interpData[virtualIndexing::O2];
        Y[n2Index_][celli] = interpData[virtualIndexing::N2];
        Y[co2Index_][celli] = interpData[virtualIndexing::CO2];
        Y[h2oIndex_][celli] = interpData[virtualIndexing::H2O];
        Y[h2Index_][celli] = interpData[virtualIndexing::H2];
        Y[coIndex_][celli] = interpData[virtualIndexing::CO];

        // Output species
        forAll(Youtput, i)
        {
            Youtput[i][celli] = interpData[VirtualSpecies_.size() + i];
        }
    }

    // Update boundaries
    forAll(Z.boundaryField(), patchi)
    {
        forAll(Z.boundaryField()[patchi],facei)
        {
            const scalarList interpData = interpolate
            (
                scalarList
                {
                    p.boundaryField()[patchi][facei], 
                    Tu.boundaryField()[patchi][facei],
                    phi().boundaryField()[patchi][facei], 
                    egrStar().boundaryField()[patchi][facei], 
                    C.boundaryField()[patchi][facei]
                },
                fields
            );

            // Virtual species
            Y[fuelIndexes_[0]].boundaryFieldRef()[patchi][facei] = interpData[virtualIndexing::fuel];
            Y[o2Index_].boundaryFieldRef()[patchi][facei] = interpData[virtualIndexing::O2];
            Y[n2Index_].boundaryFieldRef()[patchi][facei] = interpData[virtualIndexing::N2];
            Y[co2Index_].boundaryFieldRef()[patchi][facei] = interpData[virtualIndexing::CO2];
            Y[h2oIndex_].boundaryFieldRef()[patchi][facei] = interpData[virtualIndexing::H2O];
            Y[h2Index_].boundaryFieldRef()[patchi][facei] = interpData[virtualIndexing::H2];
            Y[coIndex_].boundaryFieldRef()[patchi][facei] = interpData[virtualIndexing::CO];
    
            // Output species
            forAll(Youtput, i)
            {
                Youtput[i].boundaryFieldRef()[patchi][facei] = interpData[VirtualSpecies_.size() + i];
            }
        }
    }

    forAll(Y, i)
    {
        Y[i].correctBoundaryConditions();
    }
}

Foam::volScalarField Foam::newDefinedPSRflameletLibrary::pv2Source
(
    const scalar& deltaT,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& ChiSt,
    const volScalarField& Tu,
    const volScalarField& p,
    const volScalarField& cDot,
    volScalarField& Sh
) const
{
    volScalarField pv2Dot
    (
        IOobject
        (
            typeName + "::pv2s",
            Z.time().timeName(),
            Z.time(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Z.mesh(),
        dimensionedScalar("zero", dimless/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );
    return pv2Dot;
}

Foam::tmp<volScalarField> Foam::newDefinedPSRflameletLibrary::pvSource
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
    const PtrList<volScalarField>& Y,
    const volScalarField& h,
    volScalarField& Sh
) const
{
    tmp<volScalarField> tpvDot
    (
        new volScalarField
        (
            IOobject
            (
                typeName + "::pvs",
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
    volScalarField& pvDot = tpvDot.ref();
    
    Info << typeName << ": Computing pv source" << endl;
    // Update alpha, phi, egrStar, and Zst from Z and Egr
    updateZst(Z);

    forAll(Z, celli)
    {
        bool canIgnite
        (
            (phi()[celli] >= equivMinForLibrary_)
            &&
            (phi()[celli] <= equivMaxForLibrary_)
            &&
            ((1. - C[celli]) >= SMALL) // Complete combustion
            &&
            (Tu[celli] >= tMinForLibrary_)
            &&
            (Tu[celli] <= tMaxForLibrary_)
        );
        // Skip cells that are not in the ignition range
        if (!canIgnite) {continue;}

        // Interpolate c0, cMin
        scalarList minMax = 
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
            wordList
            {
                c0Name_,
                cMaxName_
            }
        );

        const scalar cMin = minMax[0];
        const scalar cMax = minMax[1];

        // Skip cells where cMax - cMin is too small
        if (mag(cMax - cMin) < SMALL)
        {
            continue;
        }
        
        // Progress variable at beginning and end of time integration
        const scalar pv0 = C[celli];
        scalar pv1 = C[celli];

        // Perform time integration to compute the effective source term
        scalar timeLeft = deltaT;
        scalar curDt = min(timeLeft, (ATOL_*deltaT));
        bool jumped = true; // true for first iteration
        scalar cDot = 0; // progress variable derivative within time step
        std::tuple<int,int> interval = getInterval(pv1, variables_[progressVariable]); // The interval of the progress variable
        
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
            else
            {
                interval = std::make_tuple // Update interval
                (
                    std::get<1>(interval),
                    min(std::get<1>(interval) + 1, cInterval().size() - 1)
                );
                jumped = false; // reset jumped flag
                
                // Compute cDot
                if(pvSourceFromTime_)
                {
                    // Compute cDot as 
                    // cDot = (c1-c0)/(t1-t0)
                    // where c0 and c1 are the left and right values in the progress variable interval
                    // and t0 and t1 are the times at which the progress variable values are reached
                    
                    scalar c0 = cInterval()[std::get<0>(interval)];
                    scalar c1 = cInterval()[std::get<1>(interval)];

                    // Interpolate t0 and t1
                    scalar t0 = interpolate
                    (
                        scalarList
                        {
                            p[celli],
                            Tu[celli],
                            phi()[celli],
                            egrStar()[celli],
                            c0
                        },
                        pvTimeName_
                    );

                    scalar t1 = interpolate
                    (
                        scalarList
                        {
                            p[celli],
                            Tu[celli],
                            phi()[celli],
                            egrStar()[celli],
                            c1
                        },
                        pvTimeName_
                    );

                    // Compute cDot
                    cDot = (mag(t1 - t0) < VSMALL) ? 0.0 : (c1-c0)/(t1-t0);
                }
                else
                {
                    // Interpolate cDot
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
                        cDotName_
                    );
                }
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
            curDt = min(timeLeft, (ATOL_*deltaT));
        }

        // Avoid overshooting
        pv1 = min(pv1, 1.0);

        pvDot[celli] = rho.oldTime()[celli]*(pv1 - pv0)*(cMax - cMin)/deltaT;

        if(pvDot[celli] < 0.0)
        {
            pvDot[celli] = 0.0;
        }
    }

    return tpvDot;
}


volScalarField Foam::newDefinedPSRflameletLibrary::dcdp
(
    const scalar& deltaT,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& ChiSt,
    const volScalarField& Tu,
    const volScalarField& p,
    volScalarField& Sh,
    const volScalarField& pvS
) const
{
    volScalarField dcdp
    (
        IOobject
        (
            typeName + "::dcdp",
            Z.time().timeName(),
            Z.time(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Z.mesh(),
        dimensionedScalar("zero", dimless/p.dimensions(), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    forAll(Z, celli)
    {
        scalar dp = 1e5;
        scalar p0 = p[celli] - dp;
        scalar p1 = p[celli] + dp;

        scalar t0 = interpolate
        (
            scalarList
            {
                p0,
                Tu[celli],
                phi()[celli],
                egrStar()[celli],
                C[celli]
            },
            pvTimeName_
        );

        scalar t1 = interpolate
        (
            scalarList
            {
                p1,
                Tu[celli],
                phi()[celli],
                egrStar()[celli],
                C[celli]
            },
            pvTimeName_
        );

        scalar dtdp = (t0 - t1)/(p0 - p1);
        dcdp[celli] = dtdp*pvS[celli];
    }
    return dcdp;
}



Foam::tmp<volScalarField> Foam::newDefinedPSRflameletLibrary::cMax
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
    List<const volScalarField*> x;
    x.append(&p);
    x.append(&Tu);
    x.append(&phi());
    x.append(&egrStar());
    x.append(&C);

    tmp<volScalarField> tmaxC = interpolate
    (
        x,
        cMaxName_
    );

    tmaxC.ref().correctBoundaryConditions();

    return tmaxC;
}

Foam::tmp<volScalarField> Foam::newDefinedPSRflameletLibrary::c0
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
    List<const volScalarField*> x;
    x.append(&p);
    x.append(&Tu);
    x.append(&phi());
    x.append(&egrStar());
    x.append(&C);

    tmp<volScalarField> tinitC = interpolate
    (
        x,
        c0Name_
    );

    tinitC.ref().correctBoundaryConditions();

    return tinitC;
}

volScalarField Foam::newDefinedPSRflameletLibrary::ignDly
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
    List<const volScalarField*> x;
    x.append(&p);
    x.append(&Tu);
    x.append(&phi());
    x.append(&egrStar());
    x.append(&C);

    tmp<volScalarField> tauDelay = interpolate
    (
        x,
        ignDelayName_
    );

    tauDelay.ref().correctBoundaryConditions();

    return tauDelay.ref();
}

volScalarField Foam::newDefinedPSRflameletLibrary::dlyFunc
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
    List<const volScalarField*> x;
    x.append(&p);
    x.append(&Tu);
    x.append(&phi());
    x.append(&egrStar());
    x.append(&C);

    tmp<volScalarField> delayI = interpolate
    (
        x,
        CFIgnDelayName_
    );

    delayI.ref().correctBoundaryConditions();
    return delayI.ref();
}