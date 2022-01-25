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

#include "TRIF.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "zeroGradientFvPatchFields.H"
#include "fixedGradientFvPatchFields.H"
#include "fixedValueFvPatchFields.H"
#include "pdfFunctions.H"
#include "interpolateXY.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace regionModels
{
namespace flameletCombustionModels
{

void TRIF::initializeTracers()
{

    forAll(Ytracers_, kk)
    {

        IOobject Ytheader
        (
            "Yt" + Y_[kk].name(),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ
        );

        bool haveFile = Ytheader.typeHeaderOk<volScalarField>(true);

        // check if field exists and can be read
        if (haveFile)
        {

            Ytracers_.set
            (
                kk,
                new volScalarField
                (
                    IOobject
                    (
                        "Yt" + Y_[kk].name(),
                        regionMesh().time().timeName(),
                        regionMesh(),
                        IOobject::MUST_READ,
                        IOobject::AUTO_WRITE
                    ),
                    regionMesh()
                )
            );

        }
        else
        {

            Ytracers_.set
            (
                kk,
                new volScalarField
                (
                    IOobject
                    (
                        "Yt" + Y_[kk].name(),
                        regionMesh().time().timeName(),
                        regionMesh(),
                        IOobject::NO_READ,
                        IOobject::AUTO_WRITE
                    ),
                    Y_[kk]
                )
            );

        }

    }

    forAll(Youtput_, ns)
    {
        Youtput_.set
        (
            ns,
            new volScalarField
            (
                IOobject
                (
                    "Youtput" + fcl_->outputSpecies()[ns],
                    regionMesh().time().timeName(),
                    regionMesh(),
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                regionMesh(),
                dimensionedScalar("zero", dimless, 0.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );
    }

}

void TRIF::initializeHHu()
{

    if(verbose_)
    {
        Info << "TRIF::initializeHHu()" << endl;
    }

    volScalarField& hs = thermo_.he();
    volScalarField::Internal& hi = h_.ref();
    volScalarField::Internal& hsi = hs.ref();

    //h_.internalField() = hs.internalField();
    hi = hsi;
    forAll(Y_, ns)
    {
        volScalarField::Internal& Yi = Y_[ns].ref();
        scalar Hc =  gasProperties()[ns].Hf();
        forAll(Yi, celli)
        {
            hi[celli] += Yi[celli] * Hc;
        }
    }
    volScalarField::Boundary& bh = h_.boundaryFieldRef();

    forAll(Y_, ns)
    {
        forAll(Y_[ns].boundaryField(), patchi)
        {
            scalar Hc =  gasProperties_[ns].Hf();
            forAll(h_.boundaryField()[patchi], facei)
            {
                bh[patchi][facei] += Y_[ns].boundaryField()[patchi][facei] * Hc;
            }
        }
    }
    
    forAll(h_.boundaryField(), patchi)
    {
        forAll(h_.boundaryField()[patchi], facei)
        {
            bh[patchi][facei] += hs.boundaryField()[patchi][facei];
        }
    }

    if(verbose_)
    {
        Info << "created enthalpy, boundary" << endl;
    }

    forAll(T_.boundaryField(), patchi)
    {
        const fvPatchScalarField& pT = T_.boundaryField()[patchi];
        fvPatchScalarField& ph = h_.boundaryFieldRef()[patchi];
        const fvPatchScalarField& pP = p_.boundaryField()[patchi];
        if (pT.fixesValue())
        {
            forAll(pT, facei)
            {

                gasHThermoPhysics mixture = 0.0 * gasProperties_[0];

                forAll(Y_, ns)
                {
                    mixture += Y_[ns].boundaryField()[patchi][facei] * gasProperties_[ns] ;
                }

                ph[facei] = mixture.Ha(pP[facei], pT[facei]);

            }
        }
    }

    if(verbose_)
    {
        Info << "END created enthalpy, boundary" << endl;
    }

    h_.correctBoundaryConditions();

    if(verbose_)
    {
        Info << "h.correctBoundaryConditions()" << endl;
    }

    scalarField Tfromh(rho_.size());

    forAll(Tfromh, celli)
    {
        gasHThermoPhysics mixture = 0.0 * gasProperties_[0];

        forAll(Y_, ns)
        {
            mixture += Y_[ns][celli]*gasProperties_[ns];
        }

        Tfromh[celli] = mixture.THa(h_[celli], p_[celli], 800.0);

    }

    if(verbose_)
    {
        Info << "max T = " << max(T_).value() << ", min T = " << min(T_).value() << endl;
        Info << "max Tfromh = " << max(Tfromh) << ", min Tfromh = " << min(Tfromh) << endl;
    }
    volScalarField::Internal& hui = hu_;
    
   // hui = 0.0;
  //  Info << "hui" << endl;
    forAll(rho_, celli)
    {
        hui[celli] = 0.0;
        scalarField Yunb(Y_.size());
        forAll(Yunb, kk)
        {
            Yunb[kk] = Ytracers_[kk][celli];
        }

        forAll(Yunb, ns)
        {
           // hu_[celli] += Yunb[ns] * gasProperties_[ns].Ha(p_[celli], Tu_[celli]);
            hui[celli] += Yunb[ns] * gasProperties_[ns].Ha(p_[celli], Tu_[celli]);
        }
    }

    volScalarField::Boundary& bhu = hu_.boundaryFieldRef();

    forAll(hu_.boundaryField(), patchi)
    {

        const fvPatchScalarField& pP = p_.boundaryField()[patchi];

        forAll(hu_.boundaryField()[patchi], facei)
        {

            bhu[patchi][facei] = 0.0;

            scalarField Yunb(Y_.size());
            forAll(Yunb, kk)
            {
                Yunb[kk] = Ytracers_[kk].boundaryField()[patchi][facei];
            }


            forAll(Yunb, ns)
            {
                bhu[patchi][facei] += Yunb[ns] * gasProperties_[ns].Ha(pP[facei], Tu_.boundaryField()[patchi][facei]);
            }

        }
    }

    hu_.correctBoundaryConditions();

    scalarField Tufromh(rho_.size());

    forAll(Tufromh, celli)
    {
        gasHThermoPhysics mixture = 0.0 * gasProperties_[0];

        scalarField Yunb(Y_.size());
        forAll(Yunb, kk)
        {
            Yunb[kk] = Ytracers_[kk][celli];
        }

        forAll(Yunb, ns)
        {
            mixture += Yunb[ns] * gasProperties_[ns];
        }

        Tufromh[celli] = mixture.THa(hu_[celli], p_[celli], 800.0);
    }


    if(verbose_)
    {
        Info << "max TU = " << max(Tu_.internalField()) << ", min TU = " << min(Tu_.internalField()) << endl;
        Info << "max TU fromh = " << max(Tufromh) << ", min Tfromh = " << min(Tufromh) << endl;
        Pout << "Processor, max TU = " << max(Tu_.internalField()) << ", min TU = " << min(Tu_.internalField()) << endl;
        Pout << "Processor, max TU fromh = " << max(Tufromh) << ", min Tfromh = " << min(Tufromh) << endl;
    }


    forAll(rhou_, celli)
    {
        gasHThermoPhysics mixture = 0.0 * gasProperties_[0];

        scalarField Yunb(Y_.size());
        forAll(Yunb, kk)
        {
            Yunb[kk] = Ytracers_[kk][celli];
        }

        forAll(Yunb, ns)
        {
            mixture += Yunb[ns] * gasProperties_[ns];
        }

        rhou_[celli] = mixture.rho(p_[celli], Tu_[celli]);

    }

    volScalarField::Boundary& brhou = rhou_.boundaryFieldRef();

    forAll(rhou_.boundaryField(), patchi)
    {

        forAll(rhou_.boundaryField()[patchi], facei)
        {

            gasHThermoPhysics mixture = 0.0 * gasProperties_[0];

            scalarField Yunb(Y_.size());
            forAll(Yunb, kk)
            {
                Yunb[kk] = Ytracers_[kk].boundaryField()[patchi][facei];
            }

            forAll(Yunb, ns)
            {
                mixture += Yunb[ns] *gasProperties_[ns];
            }

            brhou[patchi][facei] = mixture.rho(p_.boundaryField()[patchi][facei], Tu_.boundaryField()[patchi][facei]);

        }

    }
}

wordList TRIF::hBoundaryTypes() const
{
    wordList hbt(T_.boundaryField().size());

    const volScalarField::Boundary& tbf = T_.boundaryField();

    hbt = tbf.types();

    forAll(tbf, patchi)
    {
        if (isA<fixedValueFvPatchScalarField>(tbf[patchi]))
        {
            hbt[patchi] = fixedValueFvPatchScalarField::typeName;
        }
        else if
        (
            isA<zeroGradientFvPatchScalarField>(tbf[patchi])
         || isA<fixedGradientFvPatchScalarField>(tbf[patchi])
        )
        {
            hbt[patchi] = gradientTotalEnthalpyFvPatchScalarField::typeName;
        }
        else if (isA<mixedFvPatchScalarField>(tbf[patchi]))
        {
            hbt[patchi] = mixedTotalEnthalpyFvPatchScalarField::typeName;
        }
    }

    if(verbose_)
    {
        Info << "hbt = " << hbt << endl;
    }

    return hbt;

}

wordList TRIF::huBoundaryTypes() const
{
    wordList hbtu(Tu_.boundaryField().size());

    const volScalarField::Boundary& tbf = Tu_.boundaryField();

    hbtu = tbf.types();

    forAll(tbf, patchi)
    {
        if (isA<fixedValueFvPatchScalarField>(tbf[patchi]))
        {
            hbtu[patchi] = fixedValueFvPatchScalarField::typeName;
        }
        else if
        (
            isA<zeroGradientFvPatchScalarField>(tbf[patchi])
         || isA<fixedGradientFvPatchScalarField>(tbf[patchi])
        )
        {
            hbtu[patchi] = gradientTotalUnburntEnthalpyFvPatchScalarField::typeName;
        }
        else if (isA<mixedFvPatchScalarField>(tbf[patchi]))
        {
            hbtu[patchi] = mixedTotalUnburntEnthalpyFvPatchScalarField::typeName;
        }
    }

    return hbtu;

}


void TRIF::weigthingFactorsForInterpolation
(
    scalar& f1,
    scalar& f2,
    label& ZcloseLabel,
    label& ZneighbourLabel,
    const label& curLabel,
    const scalar& Zi,
    const SortableList<scalar>& Zsort,
    const scalarField& Zpar
) const
{

    ZcloseLabel = Zsort.indices()[curLabel];
    ZneighbourLabel = -1;
    if(Zi < Zpar[ZcloseLabel])
    {
        ZneighbourLabel = ZcloseLabel - 1;
    }
    else
    {
        ZneighbourLabel = ZcloseLabel + 1;
    }

    ZcloseLabel = max(0, ZcloseLabel);

    scalar deltaZ = Zpar[ZcloseLabel] - Zpar[ZneighbourLabel];

    f1 = 0;
    f2 = 1;

    if
    (
        Zi > 1e-5
        &&
        Zi < 1.0 - 1e-5
    )
    {
        f1 = -(Zi - Zpar[ZcloseLabel])/deltaZ;
        f2 = (Zi - Zpar[ZneighbourLabel])/deltaZ;
        f1 = max(0.0, min(f1, 1.0));
        f2 = max(0.0, min(f2, 1.0));
    }

}

label TRIF::getClosestIndex(const scalar& Zi, const SortableList<scalar>& Zsort) const
{
    label lastLabel = -1;
    label curLabel = Zsort.size()/2;
    label back = 0;
    label front = Zsort.size() - 1;

    do
    {
        if(Zi > Zsort[curLabel])
        {
            back = curLabel;
            lastLabel = curLabel;
            curLabel = 0.5 * (back + front);
        }
        else
        {
            front = curLabel;
            lastLabel = curLabel;
            curLabel = 0.5 * (back + front);
        }
    }while(curLabel != lastLabel);

    return curLabel;

}


void TRIF::setVirtualFuelIndexes(const wordList& allSpecies, const wordList& speciesToIntegrate, const word& fuelName)
{



    fuelIndexCFD_ = -1;
    co2IndexCFD_ = -1;
    h2oIndexCFD_ = -1;
    o2IndexCFD_ = -1;
    n2IndexCFD_ = -1;
    coIndexCFD_ = -1;
    h2IndexCFD_ = -1;

    forAll(allSpecies, kk)
    {
        if(allSpecies[kk] == fuelName)
        {
            fuelIndexCFD_ = kk;
        }
        if(allSpecies[kk] == "CO2")
        {
            co2IndexCFD_ = kk;
        }
        if(allSpecies[kk] == "H2O")
        {
            h2oIndexCFD_ = kk;
        }
        if(allSpecies[kk] == "O2")
        {
            o2IndexCFD_ = kk;
        }
        if(allSpecies[kk] == "N2")
        {
            n2IndexCFD_ = kk;
        }
        if(allSpecies[kk] == "CO")
        {
            coIndexCFD_ = kk;
        }
        if(allSpecies[kk] == "H2")
        {
            h2IndexCFD_ = kk;
        }
    }

    fuelIndex_ = -1;
    co2Index_ = -1;
    h2oIndex_ = -1;
    o2Index_ = -1;
    n2Index_ = -1;
    coIndex_ = -1;
    h2Index_ = -1;

    forAll(Y_, kk)
    {
        if(Y_[kk].name() == fuelName)
        {
            fuelIndex_ = kk;
        }
        if(Y_[kk].name() == "CO2")
        {
            co2Index_ = kk;
        }
        if(Y_[kk].name() == "H2O")
        {
            h2oIndex_ = kk;
        }
        if(Y_[kk].name() == "O2")
        {
            o2Index_ = kk;
        }
        if(Y_[kk].name() == "N2")
        {
            n2Index_ = kk;
        }
        if(Y_[kk].name() == "CO")
        {
            coIndex_ = kk;
        }
        if(Y_[kk].name() == "H2")
        {
            h2Index_ = kk;
        }
    }

}

void TRIF::checkSpecies()
{

}

void TRIF::checkBoundaries()
{
    if(regionMesh().boundaryMesh().findPatchID(fuelInletName_) < 0 || regionMesh().boundaryMesh().findPatchID(airInletName_) < 0)
    {
        FatalErrorIn("Cannot find fuel or oxidant inlet patch names in region mesh") << nl << " check your mesh definition" << abort(FatalError);
    }
    else
    {
        fuelInletIndex_ = regionMesh().boundaryMesh().findPatchID(fuelInletName_);
        airInletIndex_ = regionMesh().boundaryMesh().findPatchID(airInletName_);
    }

    forAll(zForLibrary_, celli)
    {
        zForLibrary_[celli] = regionMesh().C()[celli].x();
    }

    volScalarField::Boundary& bzForLibrary = zForLibrary_.boundaryFieldRef();

    forAll(zForLibrary_.boundaryField()[airInletIndex_], facei)
    {
        bzForLibrary[airInletIndex_][facei] = 0.0;
    }

    forAll(zForLibrary_.boundaryField()[fuelInletIndex_], facei)
    {
        bzForLibrary[fuelInletIndex_][facei] = 1.0;
    }


    if(regionMesh().boundaryMesh().findPatchID(airInletName_) > -1)
    {

        airInletIndex_ = regionMesh().boundaryMesh().findPatchID(airInletName_);

        if(regionMesh().boundary()[airInletIndex_].size() > 0)
        {
            forAll(Y0air_, kk)
            {
                Y0air_[kk] = Y()[kk].boundaryField()[airInletIndex_][0];
            }


            forAll(YOutputAir_, kk)
            {
                YOutputAir_[kk] = Youtput_[kk].boundaryField()[airInletIndex_][0];
            }
        }
    }

    if(regionMesh().boundaryMesh().findPatchID(fuelInletName_) > -1)
    {
        fuelInletIndex_ = regionMesh().boundaryMesh().findPatchID(fuelInletName_);

        if(regionMesh().boundary()[fuelInletIndex_].size() > 0)
        {
            forAll(Y0fuel_, kk)
            {
                Y0fuel_[kk] = Y()[kk].boundaryField()[fuelInletIndex_][0];
            }

            forAll(YOutputFuel_, kk)
            {
                YOutputFuel_[kk] = Youtput_[kk].boundaryField()[fuelInletIndex_][0];
            }

        }
    }

    forAll(Y(), kk)
    {
        reduce(Y0air_[kk],sumOp<scalar>());
        reduce(Y0fuel_[kk],sumOp<scalar>());
    }

    forAll(Youtput_, kk)
    {
        reduce(YOutputAir_[kk],sumOp<scalar>());
        reduce(YOutputFuel_[kk],sumOp<scalar>());
    }

}

void TRIF::setRR()
{
    forAll(Y_, i)
    {
        RR_.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    "RR(" + this->Y_[i].name() + ')'+"TRIF",
                    regionMesh().time().timeName(),
                    regionMesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                regionMesh(),
                dimensionedScalar("zero", dimMass/dimVolume/dimTime, 0.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );

        flameletRR_.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    "flameletRR(" + this->Y_[i].name() + ')'+"TRIF",
                    primaryMesh().time().timeName(),
                    primaryMesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                primaryMesh(),
                dimensionedScalar("zero", dimMass/dimVolume/dimTime, 0.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );

    }
}

void TRIF::setGasProperties()
{
    forAll(gasProperties_, i)
    {
        gasProperties_.set
        (
            i,
            new gasHThermoPhysics
            (
                dynamic_cast<const multiComponentMixture<gasHThermoPhysics>&>
                    (thermo_).specieThermos()[i]
            )
        );
    }
}

label TRIF::nSpecie() const
{
    return Y_.size();
}


void TRIF::limitAlphaBeta(scalar& alpha, scalar& beta) const
{

        scalar fMax = 1.0 / (1.0 + (beta - 1.0)/(alpha - 1.0));

        scalar maxValue = 1000;

        if(alpha > maxAlphaBetaValue_)
        {
            alpha = 500;
            beta = ((alpha - 1.0) - fMax * (alpha - 2.0))/fMax;
        }

        if(beta > maxAlphaBetaValue_)
        {
            beta = 500;
            alpha = (1.0 + fMax * (beta - 2.0))/(1.0 - fMax);
        }


/*
    if(alpha > 500.0 || beta > 500.0)
    {

        scalar fMax = 1.0 / (1.0 + (beta-1.0)/(max((alpha - 1.0), SMALL)));

        if(alpha > 500.0)
        {
            alpha = 500;
            beta = (alpha - 1.0 - fMax*(alpha - 2.0))/max(fMax, SMALL);
        }
        else
        {
            beta = 500;
            beta = (1.0 + fMax*(beta - 2.0))/(max((1.0-fMax), SMALL));
        }

    }
*/
}

void TRIF::setInterpolationVectors()
{

    nInterp_.setSize(2*nInterpolationLevels_);

    for(label i = 0; i < nInterpolationLevels_; i++)
    {

        nInterp_[i] = epsilonPdfInterp_ * pow(10.0, scalar(i));
        if(verbose_)
        {
            Info << "i = " << i << ", nInterp = " << nInterp_[i] << endl;
        }
    }

    label reverseIndex = 0;
    for(label i = 2*nInterpolationLevels_-1; i >= nInterpolationLevels_; i--)
    {
        nInterp_[i] = 1.0 - nInterp_[reverseIndex];

        if(verbose_)
        {
            Info << "i = " << i << ", nInterp = " << nInterp_[i] << endl;
        }

        reverseIndex++;
    }

    if(verbose_)
    {
        Info << "nInterp = " << nInterp_ << endl;
    }

    scalarField deltaInterp(nInterp_.size()-1);

    for(label i = 0; i < nInterp_.size()-1; i++)
    {

        scalar nIntervals = NPdfInterp_;

        if(mag(nInterp_[i+1]-0.9) < SMALL && mag(nInterp_[i]-0.1) < SMALL)
        {
            nIntervals = MPdfInterp_;
        }

        if(coarseFuelInterpolation_)
        {
            if(nInterp_[i+1] > 0.9)
            {
                nIntervals = 1;
            }
        }

        deltaInterp[i] = (nInterp_[i+1]-nInterp_[i])/nIntervals;

    }

    label nProc = Pstream::nProcs();
    labelList curSize(nProc, 0);

    label globalZMeshSize = T_.size();

    label localZMeshSize = T_.size();
    curSize[Pstream::myProcNo()] = localZMeshSize;

    forAll(curSize, kk)
    {
        reduce(curSize[kk], sumOp<label>());
    }

    reduce(globalZMeshSize, sumOp<scalar>());

    scalar curZIndex = 1;

    zArrayInterp_.setSize(curZIndex);
    zArrayInterp_[0] = epsilonPdfInterp_;

    for(label i = 0; i < deltaInterp.size(); i++)
    {

        scalar curDelta = deltaInterp[i];
        label nIntervals = NPdfInterp_;

        if
        (
            (nInterp_[i+1] > 0.9 - SMALL)
            &&
            (nInterp_[i+1] < 0.9 + SMALL)

        )
        {
            nIntervals = MPdfInterp_;
        }

        if(coarseFuelInterpolation_)
        {
            if(nInterp_[i+1] > 0.9 + SMALL)
            {
                nIntervals = 1;
            }
        }

        for(label kk = 0; kk < nIntervals; kk++)
        {
            zArrayInterp_.setSize(curZIndex+1);
            zArrayInterp_[curZIndex] = zArrayInterp_[curZIndex-1] + curDelta;

            if(verbose_)
            {
                Info << "Z interp = " << zArrayInterp_[curZIndex] << endl;
            }

            curZIndex++;
        }

    }

    if(verbose_)
    {
        Info << "Interpolation array size is : " << zArrayInterp_.size() << ", flamelet mesh size is " << Zpar_.size() << endl;
    }

    deltaZArrayInterp_.setSize(zArrayInterp_.size() - 1);

    forAll(deltaZArrayInterp_, i)
    {
        deltaZArrayInterp_[i] = zArrayInterp_[i+1] - zArrayInterp_[i];
    }

    SortableList<scalar> Zsort_(Zpar_);

    zInterp_.setSize(Zsort_.size() + 2, 0.0);
    virtualFuelZInterp_.setSize(Zsort_.size() + 2, 0.0);
    virtualCO2ZInterp_.setSize(Zsort_.size() + 2, 0.0);
    virtualCOZInterp_.setSize(Zsort_.size() + 2, 0.0);
    virtualH2OZInterp_.setSize(Zsort_.size() + 2, 0.0);
    virtualO2ZInterp_.setSize(Zsort_.size() + 2, 0.0);
    virtualN2ZInterp_.setSize(Zsort_.size() + 2, 0.0);
    virtualH2ZInterp_.setSize(Zsort_.size() + 2, 0.0);

    YOutputInterp_.setSize(fcl_->outputSpecies().size());

    forAll(YOutputInterp_, kk)
    {
        YOutputInterp_.set
        (
            kk,
            new scalarField(Zsort_.size()+2, 0.0)
        );
    }

    YInterp_.setSize(Y_.size());

    forAll(YInterp_, kk)
    {
        YInterp_.set
        (
            kk,
            new scalarField(Zsort_.size()+2, 0.0)
        );
    }

    RRNOInterp_.setSize(globalZMeshSize + 2, 0.0);
    RRNO2Interp_.setSize(globalZMeshSize + 2, 0.0);
    RRN2OInterp_.setSize(globalZMeshSize + 2, 0.0);

    sootInterp_.setSize(globalZMeshSize + 2, 0.0);
    nsootInterp_.setSize(globalZMeshSize + 2, 0.0);
    fvInterp_.setSize(globalZMeshSize + 2, 0.0);


    if(useInterpolationForBetaPDFIntegration_ || correctMeshError_)
    {

        virtualFuelZForPDF_.setSize(zArrayInterp_.size(), 0.0);
        virtualCO2ZForPDF_.setSize(zArrayInterp_.size(), 0.0);
        virtualCOZForPDF_.setSize(zArrayInterp_.size(), 0.0);
        virtualH2OZForPDF_.setSize(zArrayInterp_.size(), 0.0);
        virtualO2ZForPDF_.setSize(zArrayInterp_.size(), 0.0);
        virtualN2ZForPDF_.setSize(zArrayInterp_.size(), 0.0);
        virtualH2ZForPDF_.setSize(zArrayInterp_.size(), 0.0);

        YOutputForPDF_.setSize(fcl_->outputSpecies().size());

        forAll(YOutputForPDF_, kk)
        {
            YOutputForPDF_.set
            (
                kk,
                new scalarField(zArrayInterp_.size(), 0.0)
            );
        }

        YForPDF_.setSize(Y_.size());

        forAll(YForPDF_, kk)
        {
            YForPDF_.set
            (
                kk,
                new scalarField(zArrayInterp_.size(), 0.0)
            );
        }

        RRNOForPDF_.setSize(zArrayInterp_.size(), 0.0);
        RRNO2ForPDF_.setSize(zArrayInterp_.size(), 0.0);
        RRN2OForPDF_.setSize(zArrayInterp_.size(), 0.0);

        sootForPDF_.setSize(zArrayInterp_.size(), 0.0);
        nsootForPDF_.setSize(zArrayInterp_.size(), 0.0);
        fvForPDF_.setSize(zArrayInterp_.size(), 0.0);

    }

}

void TRIF::setParallelVectors()
{

    label nProc = Pstream::nProcs();
    labelList curSize(nProc, 0);

    label globalZMeshSize = T_.size();

    label localZMeshSize = T_.size();
    curSize[Pstream::myProcNo()] = localZMeshSize;

    forAll(curSize, kk)
    {
        reduce(curSize[kk], sumOp<label>());
    }

    reduce(globalZMeshSize, sumOp<scalar>());

    Ypar_.setSize(Y_.size());

    forAll(Ypar_, kk)
    {
        Ypar_.set
        (
            kk,
            new scalarField(globalZMeshSize, 0.0)
        );
    }

    Zpar_.setSize(globalZMeshSize, 0.0);
    volPar_.setSize(globalZMeshSize, 0.0);
    rhoPar_.setSize(globalZMeshSize, 0.0);

    sootPar_.setSize(globalZMeshSize, 0.0);
    nsootPar_.setSize(globalZMeshSize, 0.0);
    fvPar_.setSize(globalZMeshSize, 0.0);

    RRNOPar_.setSize(globalZMeshSize, 0.0);
    RRNO2Par_.setSize(globalZMeshSize, 0.0);
    RRN2OPar_.setSize(globalZMeshSize, 0.0);

    YOutputPar_.setSize(fcl_->outputSpecies().size());

    forAll(YOutputPar_, kk)
    {
        YOutputPar_.set
        (
            kk,
            new scalarField(globalZMeshSize, 0.0)
        );
    }

    label curProc = Pstream::myProcNo();

    label startLabel = 0;

    for(label j = 1; j <= curProc; j++)
    {
        startLabel += curSize[j-1];
    }

    label endLabel = startLabel + curSize[curProc];

    virtualFuelZPar_.setSize(globalZMeshSize, 0.0);
    virtualCO2ZPar_.setSize(globalZMeshSize, 0.0);
    virtualCOZPar_.setSize(globalZMeshSize, 0.0);
    virtualH2OZPar_.setSize(globalZMeshSize, 0.0);
    virtualO2ZPar_.setSize(globalZMeshSize, 0.0);
    virtualN2ZPar_.setSize(globalZMeshSize, 0.0);
    virtualH2ZPar_.setSize(globalZMeshSize, 0.0);

    if(useInterpolationForBetaPDFIntegration_ || correctMeshError_)
    {

        virtualFuelZForPDF_.setSize(zArrayInterp_.size(), 0.0);
        virtualCO2ZForPDF_.setSize(zArrayInterp_.size(), 0.0);
        virtualCOZForPDF_.setSize(zArrayInterp_.size(), 0.0);
        virtualH2OZForPDF_.setSize(zArrayInterp_.size(), 0.0);
        virtualO2ZForPDF_.setSize(zArrayInterp_.size(), 0.0);
        virtualN2ZForPDF_.setSize(zArrayInterp_.size(), 0.0);
        virtualH2ZForPDF_.setSize(zArrayInterp_.size(), 0.0);

        YOutputForPDF_.setSize(fcl_->outputSpecies().size());
        YForPDF_.setSize(Y_.size());

        forAll(YOutputForPDF_, kk)
        {
            YOutputForPDF_.set
            (
                kk,
                new scalarField(zArrayInterp_.size(), 0.0)
            );
        }

        forAll(YForPDF_, kk)
        {
            YForPDF_.set
            (
                kk,
                new scalarField(zArrayInterp_.size(), 0.0)
            );
        }

        sootForPDF_.setSize(zArrayInterp_.size(), 0.0);
        nsootForPDF_.setSize(zArrayInterp_.size(), 0.0);
        fvForPDF_.setSize(zArrayInterp_.size(), 0.0);
        RRNOForPDF_.setSize(zArrayInterp_.size(), 0.0);

    }

}

void TRIF::updateParallelVectors()
{

    const volScalarField& sootRIF = RIFSoot_().soot();
    const volScalarField& nsootRIF = RIFSoot_().nsoot();
    const volScalarField& fvRIF = RIFSoot_().fv();

    label nProc = Pstream::nProcs();

    label curProc = Pstream::myProcNo();

    labelList curSize(nProc, 0);

    label globalZMeshSize = T_.size();

    label localZMeshSize = T_.size();
    curSize[Pstream::myProcNo()] = localZMeshSize;

    forAll(curSize, kk)
    {
        reduce(curSize[kk], sumOp<label>());
    }

    reduce(globalZMeshSize, sumOp<scalar>());

    label startLabel = 0;

    for(label j = 1; j <= curProc; j++)
    {
        startLabel += curSize[j-1];
    }

    label endLabel = startLabel + curSize[curProc];

    label curCellZ = 0;

    if(YOutputPar_.size() == 0)
    {

        YOutputPar_.setSize(Youtput_.size());

        forAll(YOutputPar_, kk)
        {
            YOutputPar_.set
            (
                kk,
                new scalarField(globalZMeshSize, 0.0)
            );
        }
    }

    if(YOutputForPDF_.size() == 0)
    {
        YOutputForPDF_.setSize(fcl_->outputSpecies().size());

        forAll(YOutputForPDF_, kk)
        {
            YOutputForPDF_.set
            (
                kk,
                new scalarField(zArrayInterp_.size(), 0.0)
            );
        }
    }

    //Info << "pre Zpar_" << endl;

    forAll(Zpar_, j)
    {
        Zpar_[j] = 0;

        volPar_[j] = 0;

        rhoPar_[j] = 0;
        sootPar_[j] = 0;
        nsootPar_[j] = 0;
        fvPar_[j] = 0;

        virtualFuelZPar_[j] = 0;
        virtualCO2ZPar_[j] = 0;
        virtualCOZPar_[j] = 0;
        virtualH2OZPar_[j] = 0;
        virtualO2ZPar_[j] = 0;
        virtualN2ZPar_[j] = 0;
        virtualH2ZPar_[j] = 0;

        forAll(Ypar_, kk)
        {
            scalarField& Ypari = Ypar_[kk];
            Ypari[j] = 0;
        }
        forAll(YOutputPar_, kk)
        {
            scalarField& YOutputPari = YOutputPar_[kk];
            YOutputPari[j] = 0;
        }

        RRNOPar_[j] = 0;
        RRNO2Par_[j] = 0;
        RRN2OPar_[j] = 0;

    }

    //Info << "post Zpar_" << endl;

    for(label j = startLabel; j < endLabel; j++)
    {

        Zpar_[j] = regionMesh().C()[curCellZ].x();

        volPar_[j] = regionMesh().V()[curCellZ];

        rhoPar_[j] = rho_[curCellZ];
        sootPar_[j] = sootRIF[curCellZ];
        nsootPar_[j] = nsootRIF[curCellZ];
        fvPar_[j] = fvRIF[curCellZ];

        virtualFuelZPar_[j] = virtualFuelZ_[curCellZ];
        virtualCO2ZPar_[j] = virtualCO2Z_[curCellZ];
        virtualCOZPar_[j] = virtualCOZ_[curCellZ];
        virtualH2OZPar_[j] = virtualH2OZ_[curCellZ];
        virtualO2ZPar_[j] = virtualO2Z_[curCellZ];
        virtualN2ZPar_[j] = virtualN2Z_[curCellZ];
        virtualH2ZPar_[j] = virtualH2Z_[curCellZ];

        forAll(Ypar_, kk)
        {
            scalarField& Ypari = Ypar_[kk];
            Ypari[j] = Y_[kk][curCellZ];
        }

        forAll(YOutputPar_, kk)
        {
            //scalarField& YOuputPari = YOutputPar_[kk];
            YOutputPar_[kk][j] = Youtput_[kk][curCellZ];
//            Pout << "YOutputPar_.size() = " << YOutputPar_[kk].size() << ", curCellZ = " << curCellZ << endl;
        }

        RRNOPar_[j] = RRNO_[curCellZ];
        RRNO2Par_[j] = RRNO2_[curCellZ];
        RRN2OPar_[j] = RRN2O_[curCellZ];

        curCellZ++;
    }

/*
    forAll(YOutputPar_, kk)
    {
        Pout << fcl_->outputSpecies()[kk] << ", output max = " << max(YOutputPar_[kk]) << ", min = " << min(YOutputPar_[kk]) << endl;
    }
*/

//    Pout << "virtualFuelZPar" << endl;
//    Pout << virtualFuelZPar_ << endl;

    //Info << "pre reduce Zpar_" << endl;

    reduce(Zpar_, sumOp<scalarField>());
    reduce(rhoPar_, sumOp<scalarField>());
    reduce(volPar_, sumOp<scalarField>());
    reduce(sootPar_, sumOp<scalarField>());
    reduce(nsootPar_, sumOp<scalarField>());
    reduce(fvPar_, sumOp<scalarField>());

    reduce(virtualFuelZPar_, sumOp<scalarField>());
    reduce(virtualCO2ZPar_, sumOp<scalarField>());
    reduce(virtualCOZPar_, sumOp<scalarField>());
    reduce(virtualH2OZPar_, sumOp<scalarField>());
    reduce(virtualO2ZPar_, sumOp<scalarField>());
    reduce(virtualN2ZPar_, sumOp<scalarField>());
    reduce(virtualH2ZPar_, sumOp<scalarField>());

    reduce(RRNOPar_, sumOp<scalarField>());
    reduce(RRNO2Par_, sumOp<scalarField>());
    reduce(RRN2OPar_, sumOp<scalarField>());


    forAll(Ypar_, kk)
    {
        reduce(Ypar_[kk], sumOp<scalarField>());
    }

    forAll(YOutputPar_, kk)
    {
        reduce(YOutputPar_[kk], sumOp<scalarField>());
    }
}


void TRIF::updateInterpolationVectors()
{

    zInterp_[0] = 0.0;
    zInterp_[zInterp_.size()-1] = 1.0;

    SortableList<scalar> Zsort_(Zpar_);

    forAll(Zsort_, i)
    {
        zInterp_[i+1] = Zsort_[i];
    }

    scalar virtualFuelZInterpFuel = 0.0;
    scalar virtualFuelZInterpOxi = 0.0;

    scalar virtualCO2ZInterpFuel = 0.0;
    scalar virtualCO2ZInterpOxi = 0.0;

    scalar virtualCOZInterpFuel = 0.0;
    scalar virtualCOZInterpOxi = 0.0;

    scalar virtualH2OZInterpFuel = 0.0;
    scalar virtualH2OZInterpOxi = 0.0;

    scalar virtualO2ZInterpFuel = 0.0;
    scalar virtualO2ZInterpOxi = 0.0;

    scalar virtualN2ZInterpFuel = 0.0;
    scalar virtualN2ZInterpOxi = 0.0;

    scalar virtualH2ZInterpFuel = 0.0;
    scalar virtualH2ZInterpOxi = 0.0;

    scalar RRNOInterpFuel = 0.0;
    scalar RRNOInterpOxi = 0.0;

    scalar RRNO2InterpFuel = 0.0;
    scalar RRNO2InterpOxi = 0.0;

    scalar RRN2OInterpFuel = 0.0;
    scalar RRN2OInterpOxi = 0.0;

    scalarField YOutputInterpFuel(fcl_->outputSpecies().size(), 0.0);
    scalarField YOutputInterpOxi(fcl_->outputSpecies().size(), 0.0);


    scalarField YInterpFuel(Y_.size(), 0.0);
    scalarField YInterpOxi(Y_.size(), 0.0);

    if(regionMesh().boundaryMesh()[fuelInletIndex_].size() > 0)
    {
        virtualFuelZInterpFuel =  virtualFuelZ_.boundaryField()[fuelInletIndex_][0];
        virtualCO2ZInterpFuel =  virtualCO2Z_.boundaryField()[fuelInletIndex_][0];
        virtualCOZInterpFuel =  virtualCOZ_.boundaryField()[fuelInletIndex_][0];
        virtualH2OZInterpFuel =  virtualH2OZ_.boundaryField()[fuelInletIndex_][0];
        virtualO2ZInterpFuel =  virtualO2Z_.boundaryField()[fuelInletIndex_][0];
        virtualN2ZInterpFuel =  virtualN2Z_.boundaryField()[fuelInletIndex_][0];
        virtualH2ZInterpFuel =  virtualH2Z_.boundaryField()[fuelInletIndex_][0];

        forAll(YOutputInterpFuel, fi)
        {
            YOutputInterpFuel[fi] = Youtput_[fi].boundaryField()[fuelInletIndex_][0];
        }

        forAll(YInterpFuel, fi)
        {
            YInterpFuel[fi] = Y_[fi].boundaryField()[fuelInletIndex_][0];
        }

        RRNOInterpFuel = RRNO_.boundaryField()[fuelInletIndex_][0];
        RRNO2InterpFuel = RRNO2_.boundaryField()[fuelInletIndex_][0];
        RRN2OInterpFuel = RRN2O_.boundaryField()[fuelInletIndex_][0];
    }

//    Info << "update::1" << endl;

    if(regionMesh().boundaryMesh()[airInletIndex_].size() > 0)
    {
        virtualFuelZInterpOxi =  virtualFuelZ_.boundaryField()[airInletIndex_][0];
        virtualCO2ZInterpOxi =  virtualCO2Z_.boundaryField()[airInletIndex_][0];
        virtualCOZInterpOxi =  virtualCOZ_.boundaryField()[airInletIndex_][0];
        virtualH2OZInterpOxi =  virtualH2OZ_.boundaryField()[airInletIndex_][0];
        virtualO2ZInterpOxi =  virtualO2Z_.boundaryField()[airInletIndex_][0];
        virtualN2ZInterpOxi =  virtualN2Z_.boundaryField()[airInletIndex_][0];
        virtualH2ZInterpOxi =  virtualH2Z_.boundaryField()[airInletIndex_][0];

        forAll(YOutputInterpOxi, fi)
        {
            YOutputInterpOxi[fi] = Youtput_[fi].boundaryField()[airInletIndex_][0];
        }

        forAll(YInterpOxi, fi)
        {
            YInterpOxi[fi] = Y_[fi].boundaryField()[airInletIndex_][0];
        }

        RRNOInterpOxi = RRNO_.boundaryField()[airInletIndex_][0];
        RRNO2InterpOxi = RRNO2_.boundaryField()[airInletIndex_][0];
        RRN2OInterpOxi = RRN2O_.boundaryField()[airInletIndex_][0];

    }

//    Info << "update::2" << endl;

    reduce(virtualFuelZInterpFuel , sumOp<scalar>());
    reduce(virtualCO2ZInterpFuel , sumOp<scalar>());
    reduce(virtualCOZInterpFuel , sumOp<scalar>());
    reduce(virtualH2OZInterpFuel , sumOp<scalar>());
    reduce(virtualO2ZInterpFuel , sumOp<scalar>());
    reduce(virtualN2ZInterpFuel , sumOp<scalar>());
    reduce(virtualH2ZInterpFuel , sumOp<scalar>());

    reduce(virtualFuelZInterpOxi , sumOp<scalar>());
    reduce(virtualCO2ZInterpOxi , sumOp<scalar>());
    reduce(virtualCOZInterpOxi , sumOp<scalar>());
    reduce(virtualH2OZInterpOxi , sumOp<scalar>());
    reduce(virtualO2ZInterpOxi , sumOp<scalar>());
    reduce(virtualN2ZInterpOxi , sumOp<scalar>());
    reduce(virtualH2ZInterpOxi , sumOp<scalar>());

    reduce(YOutputInterpFuel, sumOp<scalarField>());
    reduce(YOutputInterpOxi, sumOp<scalarField>());

    reduce(YInterpFuel, sumOp<scalarField>());
    reduce(YInterpOxi, sumOp<scalarField>());

    reduce(RRNOInterpOxi , sumOp<scalar>());
    reduce(RRNO2InterpOxi , sumOp<scalar>());
    reduce(RRN2OInterpOxi , sumOp<scalar>());

    reduce(RRNOInterpFuel , sumOp<scalar>());
    reduce(RRNO2InterpFuel , sumOp<scalar>());
    reduce(RRN2OInterpFuel , sumOp<scalar>());

    RRNOInterp_[0] = RRNOInterpOxi;
    RRNO2Interp_[0] = RRNO2InterpOxi;
    RRN2OInterp_[0] = RRN2OInterpOxi;

    RRNOInterp_[virtualFuelZInterp_.size() - 1] = RRNOInterpFuel;
    RRNO2Interp_[virtualFuelZInterp_.size() - 1] = RRNO2InterpFuel;
    RRN2OInterp_[virtualFuelZInterp_.size() - 1] = RRN2OInterpFuel;

    virtualFuelZInterp_[0] = virtualFuelZInterpOxi;
    virtualFuelZInterp_[virtualFuelZInterp_.size() - 1] = virtualFuelZInterpFuel;

    virtualCO2ZInterp_[0] = virtualCO2ZInterpOxi;
    virtualCO2ZInterp_[virtualCO2ZInterp_.size() - 1] = virtualCO2ZInterpFuel;

    virtualCOZInterp_[0] = virtualCOZInterpOxi;
    virtualCOZInterp_[virtualCOZInterp_.size() - 1] = virtualCOZInterpFuel;

    virtualO2ZInterp_[0] = virtualO2ZInterpOxi;
    virtualO2ZInterp_[virtualO2ZInterp_.size() - 1] = virtualO2ZInterpFuel;

    virtualN2ZInterp_[0] = virtualN2ZInterpOxi;
    virtualN2ZInterp_[virtualN2ZInterp_.size() - 1] = virtualN2ZInterpFuel;

    virtualH2ZInterp_[0] = virtualH2ZInterpOxi;
    virtualH2ZInterp_[virtualH2ZInterp_.size() - 1] = virtualH2ZInterpFuel;

    virtualH2OZInterp_[0] = virtualH2OZInterpOxi;
    virtualH2OZInterp_[virtualH2OZInterp_.size() - 1] = virtualH2OZInterpFuel;

//    Info << "update::3" << endl;

    if(YOutputInterp_.size() == 0)
    {
        YOutputInterp_.setSize(fcl_->outputSpecies().size());

        forAll(YOutputInterp_, kk)
        {
            YOutputInterp_.set
            (
                kk,
                new scalarField(Zsort_.size()+2, 0.0)
            );
        }
    }

//    Info << "update::4" << endl;

    forAll(YOutputInterp_, fi)
    {
        YOutputInterp_[fi][0] = YOutputInterpOxi[fi];
        YOutputInterp_[fi][YOutputInterp_[fi].size() - 1] = YOutputInterpFuel[fi];
    }

    forAll(YInterp_, fi)
    {
        YInterp_[fi][0] = YInterpOxi[fi];
        YInterp_[fi][YInterp_[fi].size() - 1] = YInterpFuel[fi];
    }

//    Info << "update::5" << endl;

    for(label iz = 0; iz < Zsort_.size() ; iz++)
    {
        label curIndex = Zsort_.indices()[iz];

        virtualFuelZInterp_[iz+1] = virtualFuelZPar_[curIndex];
        virtualCO2ZInterp_[iz+1] = virtualCO2ZPar_[curIndex];
        virtualCOZInterp_[iz+1] = virtualCOZPar_[curIndex];
        virtualO2ZInterp_[iz+1] = virtualO2ZPar_[curIndex];
        virtualN2ZInterp_[iz+1] = virtualN2ZPar_[curIndex];
        virtualH2ZInterp_[iz+1] = virtualH2ZPar_[curIndex];
        virtualH2OZInterp_[iz+1] = virtualH2OZPar_[curIndex];

        //Info << "iz = " << iz+1 << ", f = " << virtualFuelZInterp_[iz+1] << ", CO = " << virtualCOZInterp_[iz+1] << endl;

        forAll(YOutputInterp_, fi)
        {
            YOutputInterp_[fi][iz+1] = YOutputPar_[fi][curIndex];
        }

        forAll(YInterp_, fi)
        {
            YInterp_[fi][iz+1] = Ypar_[fi][curIndex];
        }

        sootInterp_[iz+1] = sootPar_[curIndex];
        nsootInterp_[iz+1] = nsootPar_[curIndex];
        fvInterp_[iz+1] = fvPar_[curIndex];

        RRNOInterp_[iz+1] = RRNOPar_[curIndex];
        RRNO2Interp_[iz+1] = RRNO2Par_[curIndex];
        RRN2OInterp_[iz+1] = RRN2OPar_[curIndex];

    }

    if(verbose_)
    {

        Info << "zInterp_ size = " << zInterp_.size()
            << ", zArrayInterp_.size()  = " << zArrayInterp_.size()
            << ", virtualFuelZInterp_.size() = " << virtualFuelZInterp_.size() << endl;
    }
//    Info << "update::6" << endl;

    if(useInterpolationForBetaPDFIntegration_ || correctMeshError_)
    {


        if(YOutputForPDF_.size() == 0)
        {
            YOutputForPDF_.setSize(fcl_->outputSpecies().size());

            forAll(YOutputForPDF_, kk)
            {
                YOutputForPDF_.set
                (
                    kk,
                    new scalarField(zArrayInterp_.size(), 0.0)
                );
            }
        }

        forAll(zArrayInterp_, izi)
        {

            virtualFuelZForPDF_[izi] = interpolateXY(zArrayInterp_[izi], zInterp_, virtualFuelZInterp_);

            //Info << "zArrayInterp_ = " << zArrayInterp_[izi] << ", fuel = " << virtualFuelZForPDF_[izi] << endl;

            virtualCO2ZForPDF_[izi] = interpolateXY(zArrayInterp_[izi], zInterp_, virtualCO2ZInterp_);
            virtualCOZForPDF_[izi] = interpolateXY(zArrayInterp_[izi], zInterp_, virtualCOZInterp_);
            virtualH2OZForPDF_[izi] = interpolateXY(zArrayInterp_[izi]          , zInterp_, virtualH2OZInterp_);
            virtualO2ZForPDF_[izi] = interpolateXY(zArrayInterp_[izi], zInterp_, virtualO2ZInterp_);
            virtualN2ZForPDF_[izi] = interpolateXY(zArrayInterp_[izi], zInterp_, virtualN2ZInterp_);
            virtualH2ZForPDF_[izi] = interpolateXY(zArrayInterp_[izi], zInterp_, virtualH2ZInterp_);

            forAll(YOutputForPDF_, ns)
            {
                YOutputForPDF_[ns][izi] = interpolateXY(zArrayInterp_[izi], zInterp_, YOutputInterp_[ns]);
            }

            forAll(YForPDF_, ns)
            {
                YForPDF_[ns][izi] = interpolateXY(zArrayInterp_[izi], zInterp_, YInterp_[ns]);
            }

            if(integrateSootInBetaPDF_)
            {
                sootForPDF_[izi] = interpolateXY(zArrayInterp_[izi], zInterp_, sootInterp_);
                nsootForPDF_[izi] = interpolateXY(zArrayInterp_[izi], zInterp_, nsootInterp_);
                fvForPDF_[izi] = interpolateXY(zArrayInterp_[izi], zInterp_, fvInterp_);
            }

            RRNOForPDF_[izi] = interpolateXY(zArrayInterp_[izi], zInterp_, RRNOInterp_);

        }

    }

    if(verbose_)
    {
        Info << "zArrayInterp_.size() = " << zArrayInterp_.size() << ", Z = 0  : " <<  zArrayInterp_[0] << ", Z = 1  : " <<  zArrayInterp_[zArrayInterp_.size() - 1] << endl;
    }


}


}
}
}
