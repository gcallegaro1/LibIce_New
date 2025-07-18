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

#include "tabulatedLFSMultiData.H"
#include "addToRunTimeSelectionTable.H"
#include "pdfFunctions.H"
#include "zeroGradientFvPatchField.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{



tmp<volScalarField> tabulatedLFSMultiData::SuFromBetaPDF
(
    const volScalarField& Z,
    const volScalarField& Z2,
    scalar stoichiometricMixtureFraction,
    const volScalarField& alphaPDF,
    const volScalarField& betaPDF
)  const
{

    Info << "Computing laminar flame speed with beta-pdf" << endl;

    tmp<volScalarField> tSuBetaPDF
    (
        new volScalarField
        (
            IOobject
            (
                "SuBetaPDF",
                Z.time().timeName(),
                Z.mesh(),
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            Z.mesh(),
            dimensionedScalar("zero",dimVelocity,0.0),
            zeroGradientFvPatchScalarField::typeName
        )
    );

    volScalarField& betaPDFSu = tSuBetaPDF.ref();

    const volScalarField& phi =
        const_cast<volScalarField&>
        (p_.mesh().lookupObject<volScalarField>("Eqvr"));

    const volScalarField& egr =
        const_cast<volScalarField&>
        (p_.mesh().lookupObject<volScalarField>(egrFieldName_));


    scalar maxPhi = max(phi).value();
    scalar minPhi = min(phi).value();
    reduce(maxPhi, maxOp<scalar>());
    reduce(minPhi, minOp<scalar>());
    Info << "max Phi = " << maxPhi << ", min Phi = " << minPhi << endl;

    scalar maxEgr = max(egr).value();
    scalar minEgr = min(egr).value();
    reduce(maxEgr, maxOp<scalar>());
    reduce(minEgr, minOp<scalar>());
    Info << "max EGR = " << maxEgr*100 << " %" << ", min EGR = " << minEgr*100 << " %" << endl;

    // initialization of vectors for integration

    scalar epsilon = 1e-6;
    label N = 20;
    label M = 20;

    scalar NVec[12];
    scalar delta[11];

    NVec[0] = epsilon;
    NVec[1] = 1e-5;
    NVec[2] = 1e-4;
    NVec[3] = 1e-3;
    NVec[4] = 1e-2;
    NVec[5] = 1e-1;
    NVec[6] = 1.0 - NVec[5];
    NVec[7] = 1.0 - NVec[4];
    NVec[8] = 1.0 - NVec[3];
    NVec[9] = 1.0 - NVec[2];
    NVec[10] = 1.0 - NVec[1];
    NVec[11] = 1.0 - NVec[0];

    for(label i = 0; i < 11; i++)
    {

        scalar nIntervals = N;

        if(NVec[i+1] == NVec[6])
        {
            nIntervals = M;
        }

        delta[i] = (NVec[i+1]-NVec[i])/nIntervals;

    }


    scalar curZIndex = 1;

    scalarField zArray(curZIndex);
    zArray[0] = epsilon;

    for(label i = 0; i < 11; i++)
    {

        scalar curDelta = delta[i];
        label nIntervals = N;

        if
        (
            (NVec[i+1] > 0.9 - SMALL)
            &&
            (NVec[i+1] < 0.9 + SMALL)

        )
        {
            nIntervals = M;
        }

        for(label kk = 0; kk < nIntervals; kk++)
        {
            zArray.setSize(curZIndex+1);
            zArray[curZIndex] = zArray[curZIndex-1] + curDelta;

            curZIndex++;
        }

    }

    scalarField deltaZArray(zArray.size() - 1);

    for(label i = 1; i < zArray.size(); i++)
    {
        deltaZArray[i-1] = zArray[i] - zArray[i-1];
    }

    scalar stoichAF = 1.0 / stoichiometricMixtureFraction - 1.0;
    scalarField curAf = (1.0 / zArray - 1.0);
    scalarField curPhi = stoichAF/curAf;

    //- Retrieve Su from tabDataName
    word LFSName = "laminarFlameSpeedTable"; 
    label LFSLabel = getTabDataIndex(LFSName);

    //- Get multi-linear interpolated Su value
    forAll(Z, celli)
    {

        scalar segZ = Z2[celli]/(Z[celli]*(1.0-Z[celli]));
        
        if(segZ < 1e-3)
        {

            betaPDFSu[celli] =  tabDataPTPhi
                                (
                                    tabData_[LFSLabel],
                                    LFSName,
                                    p_[celli],
                                    Tu_[celli],
                                    phi[celli],
                                    egr[celli]
                                );
        
        }
        else
        {
                        
            scalar den = 0.0;
            scalar norm = 0.0;

            for(label i = 1; i < zArray.size(); i++)
            {
                scalar pdfBack = pdf(alphaPDF[celli], betaPDF[celli], zArray[i-1]);
                scalar pdfFwd = pdf(alphaPDF[celli], betaPDF[celli], zArray[i]);

                scalar curPhiBack = curPhi[i-1];//stoichAF  / (1.0 / zArray[i-1] - 1.0);
                scalar curPhiFwd = curPhi[i];//stoichAF  / (1.0 / zArray[i] - 1.0);

                scalar curSuBack =  tabDataPTPhi
                                    (
                                        tabData_[LFSLabel],
                                        LFSName,
                                        p_[celli],
                                        Tu_[celli],
                                        curPhiBack,
                                        egr[celli]
                                    );
                scalar curSuFwd =  tabDataPTPhi
                                    (
                                        tabData_[LFSLabel],
                                        LFSName,
                                        p_[celli],
                                        Tu_[celli],
                                        curPhiFwd,
                                        egr[celli]
                                    );

                scalar fback = pdfBack * max(curSuBack, 0);
                scalar ffwd = pdfFwd * max(curSuFwd, 0);

                den += 0.5 * (fback + ffwd) * (deltaZArray[i-1]);
                norm += 0.5 * (pdfBack + pdfFwd) * (deltaZArray[i-1]);

            }

            betaPDFSu[celli] = den/(norm+VSMALL);
        
        }

    }

    return tSuBetaPDF;


}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
