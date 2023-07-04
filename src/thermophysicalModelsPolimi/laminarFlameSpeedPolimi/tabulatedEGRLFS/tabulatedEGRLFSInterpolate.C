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

#include "tabulatedEGRLFS.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


scalar tabulatedEGRLFS::SuRef
(
    scalar phi
) const
{

/*
    if(uniformEqvr_)
    {
        phi = uniformEqvrValue_;
    }

    if (phi > SMALL)
    {
        return W_*pow(phi, eta_)*exp(-xi_*sqr(phi - 1.075));
    }
    else
    {
        return 0.0;
    }
*/
    return 0;

}


scalar tabulatedEGRLFS::Su0pTphi
(
    scalar p,
    scalar Tu,
    scalar phi,
    scalar Yres
) const
{

    scalar eqvi = min(max(phi, eqvMin_), eqvMax_);
    scalar Tui = min(max(Tu, TMin_), TMax_);
    scalar pi = min(max(p, pMin_), pMax_);
    scalar egri = min(max(Yres, EGRMin_), EGRMax_);

    label ipPrev, ipNext;
    getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

    label ieqvPrev, ieqvNext;
    getClosestIndexes(ieqvPrev, ieqvNext, eqvi, eqvInterval_, eqvMin_, eqvMax_);

    label ituPrev, ituNext;
    getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);
    
    label iegrPrev, iegrNext;
    getClosestIndexes(iegrPrev, iegrNext, egri, egrInterval_, EGRMin_, EGRMax_);


    scalar Su = multiLinearInterpolation
    (
        ieqvPrev,
        ieqvNext,
        ituPrev,
        ituNext,
        ipPrev,
        ipNext,
        iegrPrev,
        iegrNext,
        pi,
        Tui,
        eqvi,
        egri,
        LFSData_
    );

    return Su;
}


tmp<volScalarField> tabulatedEGRLFS::Su0pTphi
(
    const volScalarField& p,
    const volScalarField& Tu,
    const volScalarField& phi,
    const volScalarField& egr
) const
{
    tmp<volScalarField> tSu0
    (
        new volScalarField
        (
            IOobject
            (
                "Su0",
                p.time().timeName(),
                p.db(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            p.mesh(),
            dimensionedScalar("Su0", dimVelocity, 0.0)
        )
    );

    volScalarField& Su0 = tSu0.ref();

    forAll(Su0, celli)
    {
        Su0[celli] = Su0pTphi(p[celli], Tu[celli], phi[celli], egr[celli]);
    }

    volScalarField::Boundary& bSu0 =  Su0.boundaryFieldRef();

    forAll(Su0.boundaryField(), patchi)
    {
        forAll(Su0.boundaryField()[patchi], facei)
        {
            bSu0[patchi][facei] =
                Su0pTphi
                (
                    p.boundaryField()[patchi][facei],
                    Tu.boundaryField()[patchi][facei],
                    phi.boundaryField()[patchi][facei],
                    egr.boundaryField()[patchi][facei]
                );
        }
    }

    return tSu0;
}


// **************************************** //


scalar tabulatedEGRLFS::deltaLpTphi
(
    scalar p,
    scalar Tu,
    scalar phi,
    scalar Yres
) const
{

    scalar eqvi = min(max(phi, eqvMin_), eqvMax_);
    scalar Tui = min(max(Tu, TMin_), TMax_);
    scalar pi = min(max(p, pMin_), pMax_);
    scalar egri = min(max(Yres, EGRMin_), EGRMax_);

    label ipPrev, ipNext;
    getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

    label ieqvPrev, ieqvNext;
    getClosestIndexes(ieqvPrev, ieqvNext, eqvi, eqvInterval_, eqvMin_, eqvMax_);

    label ituPrev, ituNext;
    getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);
    
    label iegrPrev, iegrNext;
    getClosestIndexes(iegrPrev, iegrNext, egri, egrInterval_, EGRMin_, EGRMax_);


    scalar deltaL = multiLinearInterpolation
    (
        ieqvPrev,
        ieqvNext,
        ituPrev,
        ituNext,
        ipPrev,
        ipNext,
        iegrPrev,
        iegrNext,
        pi,
        Tui,
        eqvi,
        egri,
        deltaLData_
    );

    return deltaL;
}


tmp<volScalarField> tabulatedEGRLFS::deltaLpTphi
(
    const volScalarField& p,
    const volScalarField& Tu,
    const volScalarField& phi,
    const volScalarField& egr
) const
{

    tmp<volScalarField> tdeltaL
    (
        new volScalarField
        (
            IOobject
            (
                "deltaL",
                p.time().timeName(),
                p.db(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            p.mesh(),
            dimensionedScalar("deltaL", dimLength, 0.0)
        )
    );

    volScalarField& deltaL = tdeltaL.ref();

    forAll(deltaL, celli)
    {
        deltaL[celli] = deltaLpTphi(p[celli], Tu[celli], phi[celli], egr[celli]);
    }

    volScalarField::Boundary& bdeltaL =  deltaL.boundaryFieldRef();

    forAll(deltaL.boundaryField(), patchi)
    {
        forAll(deltaL.boundaryField()[patchi], facei)
        {
            bdeltaL[patchi][facei] =
                deltaLpTphi
                (
                    p.boundaryField()[patchi][facei],
                    Tu.boundaryField()[patchi][facei],
                    phi.boundaryField()[patchi][facei],
                    egr.boundaryField()[patchi][facei]
                );
        }
    }

    return tdeltaL;
}

// **************************************** //


scalar Foam::tabulatedEGRLFS::multiLinearInterpolation
(
    label ieqvPrev,
    label ieqvNext,
    label itPrev,
    label itNext,
    label ipPrev,
    label ipNext,
    label iegrPrev,
    label iegrNext,
    scalar p,
    scalar T,
    scalar eqv,
    scalar egr,
    const scalarIOList& dataField
) const
{

    scalarField queryPoint(nDimensions_, 0);

    queryPoint[pressure] = p;
    queryPoint[mixtureFraction] = eqv;
    queryPoint[temperature] = T;
    queryPoint[EGR] = egr;

    #include "getDefinedEGRLFSIndexes.H"

    if(tableIndexesSize == 1)
    {
        // compute index and return exact point location
        label curIndexInTable = getTableFullIndex(ipPrev, itPrev, ieqvPrev, iegrPrev);

        scalar interpolatedData = dataField[curIndexInTable];

        return interpolatedData;
    }

    #include "calcDefinedEGRLFSWeights.H"

    scalarField weights(tableIndexes.size(), 1);

    scalar interpolatedValue(0.0);

    forAll(weights, i)
    {
        forAll(activeCoord, j)
        {

            activeCoord[j]?
            weights[i] *= mag(queryPoint[j] - dataIntervals_[j][oppositeIndexes[i][j]])
            :
            weights[i] *= 1.0
            ;
        }

        label curTableIndex = getTableFullIndex
                                            (
                                                tableIndexes[i][pressure],
                                                tableIndexes[i][temperature],
                                                tableIndexes[i][mixtureFraction],
                                                tableIndexes[i][EGR]
                                            );

        interpolatedValue +=
                                        weights[i]
                                        *
                                        dataField[curTableIndex];

    }

    return interpolatedValue/totalVolume;

}



}
