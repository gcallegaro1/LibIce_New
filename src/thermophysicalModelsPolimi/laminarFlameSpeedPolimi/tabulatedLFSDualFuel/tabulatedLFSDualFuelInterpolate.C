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

#include "tabulatedLFSDualFuel.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


scalar tabulatedLFSDualFuel::Su0pTphi
(
    scalar p,
    scalar Tu,
    scalar ZFuel1,
    scalar ZFuel2
) const
{
    scalar pi = min(max(p, pMin_), pMax_);
    scalar Tui = min(max(Tu, TMin_), TMax_);
    scalar zi1 = min(max(ZFuel1, ZMin_1), ZMax_1);
    scalar zi2 = min(max(ZFuel2, ZMin_2), ZMax_2);


    label ipPrev, ipNext;
    getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);
    
    label ituPrev, ituNext;
    getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);
    
    label izPrev1, izNext1;
    getClosestIndexes(izPrev1, izNext1, zi1, zInterval_1, ZMin_1, ZMax_1);

    label izPrev2, izNext2;
    getClosestIndexes(izPrev2, izNext2, zi2, zInterval_2, ZMin_2, ZMax_2);
    

    scalar Su = multiLinearInterpolation
    (
        izPrev1,
        izNext1,
        izPrev2,
        izNext2,
        ituPrev,
        ituNext,
        ipPrev,
        ipNext,
        pi,
        Tui,
        zi1,
        zi2,
        LFSData_
    );


    return Su;
}


tmp<volScalarField> tabulatedLFSDualFuel::Su0pTphi
(
    const volScalarField& p,
    const volScalarField& Tu,
    const volScalarField& ZFuel1,
    const volScalarField& ZFuel2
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
        Su0[celli] = Su0pTphi(p[celli], Tu[celli], ZFuel1[celli], ZFuel2[celli]);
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
                    ZFuel1.boundaryField()[patchi][facei],
                    ZFuel2.boundaryField()[patchi][facei]
                );
        }
    }

    return tSu0;
}


// **************************************** //


scalar tabulatedLFSDualFuel::deltaLpTphi
(
    scalar p,
    scalar Tu,
    scalar ZFuel1,
    scalar ZFuel2
) const
{
    scalar pi = min(max(p, pMin_), pMax_);
    scalar Tui = min(max(Tu, TMin_), TMax_);
    scalar zi1 = min(max(ZFuel1, ZMin_1), ZMax_1);
    scalar zi2 = min(max(ZFuel2, ZMin_2), ZMax_2);


    label ipPrev, ipNext;
    getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);
    
    label ituPrev, ituNext;
    getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);
    
    label izPrev1, izNext1;
    getClosestIndexes(izPrev1, izNext1, zi1, zInterval_1, ZMin_1, ZMax_1);

    label izPrev2, izNext2;
    getClosestIndexes(izPrev2, izNext2, zi2, zInterval_2, ZMin_2, ZMax_2);
    

    scalar deltaL = multiLinearInterpolation
    (
        izPrev1,
        izNext1,
        izPrev2,
        izNext2,
        ituPrev,
        ituNext,
        ipPrev,
        ipNext,
        pi,
        Tui,
        zi1,
        zi2,
        deltaLData_
    );
    

    return deltaL;
}


tmp<volScalarField> tabulatedLFSDualFuel::deltaLpTphi
(
    const volScalarField& p,
    const volScalarField& Tu,
    const volScalarField& ZFuel1,
    const volScalarField& ZFuel2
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
        deltaL[celli] = deltaLpTphi(p[celli], Tu[celli], ZFuel1[celli], ZFuel2[celli]);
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
                    ZFuel1.boundaryField()[patchi][facei],
                    ZFuel2.boundaryField()[patchi][facei]
                );
        }
    }

    return tdeltaL;
}

// **************************************** //


scalar tabulatedLFSDualFuel::alphaStoichZ1Z2
(
    scalar ZFuel1,
    scalar ZFuel2
) const
{
    scalar zi1 = min(max(ZFuel1, ZMinAS_1), ZMaxAS_1);
    scalar zi2 = min(max(ZFuel2, ZMinAS_2), ZMaxAS_2);


    label izPrev1, izNext1;
    getClosestIndexes(izPrev1, izNext1, zi1, zIntervalAS_1, ZMinAS_1, ZMaxAS_1);

    label izPrev2, izNext2;
    getClosestIndexes(izPrev2, izNext2, zi2, zIntervalAS_2, ZMinAS_2, ZMaxAS_2);
    

    scalar alphaStoich = multiLinearInterpolation
    (
        izPrev1,
        izNext1,
        izPrev2,
        izNext2,
        zi1,
        zi2,
        alphaStoichData_
    );
    

    return alphaStoich;
}


tmp<volScalarField> tabulatedLFSDualFuel::alphaStoichZ1Z2
(
    const volScalarField& p,
    const volScalarField& ZFuel1,
    const volScalarField& ZFuel2
) const
{
    
    tmp<volScalarField> tAlphaStoich
    (
        new volScalarField
        (
            IOobject
            (
                "alphaStoich",
                p.time().timeName(),
                p.db(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            p.mesh(),
            dimensionedScalar("alphaStoich", dimless, 0.0)
        )
    );

    volScalarField& alphaStoich = tAlphaStoich.ref();

    forAll(alphaStoich, celli)
    {
        alphaStoich[celli] = alphaStoichZ1Z2(ZFuel1[celli], ZFuel2[celli]);
    }

    volScalarField::Boundary& bAlphaStoich =  alphaStoich.boundaryFieldRef();

    forAll(alphaStoich.boundaryField(), patchi)
    {
        forAll(alphaStoich.boundaryField()[patchi], facei)
        {
            bAlphaStoich[patchi][facei] =
                alphaStoichZ1Z2
                (
                    ZFuel1.boundaryField()[patchi][facei],
                    ZFuel2.boundaryField()[patchi][facei]
                );
        }
    }

    return tAlphaStoich;
}

// **************************************** //


scalar Foam::tabulatedLFSDualFuel::multiLinearInterpolation
(
    label izPrev1,
    label izNext1,
    label izPrev2,
    label izNext2,
    label itPrev,
    label itNext,
    label ipPrev,
    label ipNext,
    scalar p,
    scalar T,
    scalar ZFuel1,
    scalar ZFuel2,
    const scalarIOList& dataField
) const
{

    scalarField queryPoint(nDimensions_, 0);

    queryPoint[pressure] = p;
    queryPoint[temperature] = T;
    queryPoint[mixtureFraction1] = ZFuel1;
    queryPoint[mixtureFraction2] = ZFuel2;

    #include "getDefinedLFSDualFuelIndexes.H"

    if(tableIndexesSize == 1)
    {
        // compute index and return exact point location
        label curIndexInTable = getTableFullIndex(ipPrev, itPrev, izPrev1, izPrev2);

        scalar interpolatedData = dataField[curIndexInTable];

        return interpolatedData;
    }

    #include "calcDefinedLFSDualFuelWeights.H"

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
                                                tableIndexes[i][mixtureFraction1],
                                                tableIndexes[i][mixtureFraction2]
                                            );

        interpolatedValue +=
                                        weights[i]
                                        *
                                        dataField[curTableIndex];

    }

    return interpolatedValue/totalVolume;

}


scalar Foam::tabulatedLFSDualFuel::multiLinearInterpolation
(
    label izPrev1,
    label izNext1,
    label izPrev2,
    label izNext2,
    scalar ZFuel1,
    scalar ZFuel2,
    const scalarIOList& dataField
) const
{

    scalarField queryPoint(nDimensionsAS_, 0);

    queryPoint[mixtureFraction1] = ZFuel1;
    queryPoint[mixtureFraction2] = ZFuel2;

    #include "getDefinedASDualFuelIndexes.H"

    if(tableIndexesSize == 1)
    {
        // compute index and return exact point location
        label curIndexInTable = getTableFullIndex(izPrev1, izPrev2);

        scalar interpolatedData = dataField[curIndexInTable];

        return interpolatedData;
    }

    #include "calcDefinedASDualFuelWeights.H"

    scalarField weights(tableIndexes.size(), 1);

    scalar interpolatedValue(0.0);

    forAll(weights, i)
    {
        forAll(activeCoord, j)
        {

            activeCoord[j]?
            weights[i] *= mag(queryPoint[j] - dataIntervalsAS_[j][oppositeIndexes[i][j]])
            :
            weights[i] *= 1.0
            ;
        }

        label curTableIndex = getTableFullIndex
                                            (
                                                tableIndexes[i][mixtureFraction1],
                                                tableIndexes[i][mixtureFraction2]
                                            );

        interpolatedValue +=
                                        weights[i]
                                        *
                                        dataField[curTableIndex];

    }

    return interpolatedValue/totalVolume;

}



}
