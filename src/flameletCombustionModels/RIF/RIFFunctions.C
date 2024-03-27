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

#include "RIF.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "zeroGradientFvPatchFields.H"
#include "fixedValueFvPatchFields.H"
#include "pdfFunctions.H"
#include "interpolateXY.H"
#include "specieElement.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace regionModels
{
namespace flameletCombustionModels
{


void RIF::limitAlphaBeta(scalar& alpha, scalar& beta) const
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

void RIF::setInterpolationVectors()
{


    if(interpolationMethod_ == "graded")
    {

        nInterp_.setSize(2*nInterpolationLevels_);

        for(label i = 0; i < nInterpolationLevels_; i++)
        {

            nInterp_[i] = epsilonPdfInterp_ * pow(10.0, scalar(i));
            //Info << "i = " << i << ", nInterp = " << nInterp_[i] << endl;
        }

        label reverseIndex = 0;
        for(label i = 2*nInterpolationLevels_-1; i >= nInterpolationLevels_; i--)
        {
            nInterp_[i] = 1.0 - nInterp_[reverseIndex];

            //Info << "i = " << i << ", nInterp = " << nInterp_[i] << endl;

            reverseIndex++;
        }

        //Info << "nInterp = " << nInterp_ << endl;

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

        /*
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
        */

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
                //Info << "Z interp = " << zArrayInterp_[curZIndex] << endl;
                curZIndex++;
            }

        }

        //Info << "Interpolation array size is : " << zArrayInterp_.size() << ", flamelet mesh size is " << Zpar_.size() << endl;
        deltaZArrayInterp_.setSize(zArrayInterp_.size() - 1);

        forAll(deltaZArrayInterp_, i)
        {
            deltaZArrayInterp_[i] = zArrayInterp_[i+1] - zArrayInterp_[i];
        }
    }
    else if(interpolationMethod_ == "uniform")
    {

        // UNIFORM INTERPOLATION GRID

        zArrayInterp_.setSize(nUniformIntervals_+1);
        zArrayInterp_[0] = 0;
        scalar deltaZUniform = 1.0 / scalar(nUniformIntervals_);
        for(label deltai = 1; deltai < zArrayInterp_.size(); deltai++)
        {
            zArrayInterp_[deltai] = zArrayInterp_[deltai-1] + deltaZUniform;
        }

        zArrayInterp_[0] = 1e-12;
        zArrayInterp_[zArrayInterp_.size()-1] = 1.0 - zArrayInterp_[0];

        /*
        nInterp_.setSize(2*nInterpolationLevels_);

        for(label i = 0; i < nInterpolationLevels_; i++)
        {

            nInterp_[i] = epsilonPdfInterp_ * pow(10.0, scalar(i));
            //Info << "i = " << i << ", nInterp = " << nInterp_[i] << endl;
        }

        label reverseIndex = 0;
        for(label i = 2*nInterpolationLevels_-1; i >= nInterpolationLevels_; i--)
        {
            nInterp_[i] = 1.0 - nInterp_[reverseIndex];

            //Info << "i = " << i << ", nInterp = " << nInterp_[i] << endl;

            reverseIndex++;
        }

        //Info << "nInterp = " << nInterp_ << endl;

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
                //Info << "Z interp = " << zArrayInterp_[curZIndex] << endl;
                curZIndex++;
            }

        }

        //Info << "Interpolation array size is : " << zArrayInterp_.size() << ", flamelet mesh size is " << Zpar_.size() << endl;

        */

        deltaZArrayInterp_.setSize(zArrayInterp_.size() - 1);

        forAll(deltaZArrayInterp_, i)
        {
            deltaZArrayInterp_[i] = zArrayInterp_[i+1] - zArrayInterp_[i];
        }
        
        Info << "uniform interpolation" << zArrayInterp_ << endl;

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

    SortableList<scalar> Zsort_(Zpar_);

    zInterp_.setSize(Zsort_.size() + 2, 0.0);
    virtualFuelZInterp_.setSize(Zsort_.size() + 2, 0.0);
    virtualCO2ZInterp_.setSize(Zsort_.size() + 2, 0.0);
    virtualCOZInterp_.setSize(Zsort_.size() + 2, 0.0);
    virtualH2OZInterp_.setSize(Zsort_.size() + 2, 0.0);
    virtualO2ZInterp_.setSize(Zsort_.size() + 2, 0.0);
    virtualN2ZInterp_.setSize(Zsort_.size() + 2, 0.0);
    virtualH2ZInterp_.setSize(Zsort_.size() + 2, 0.0);

    YOutputInterp_.setSize(outputSpeciesIndexes_.size());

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

    RRSpeciesInterp_.setSize(RRSpeciesIndexes_.size());

    forAll(RRSpeciesInterp_, kk)
    {
        RRSpeciesInterp_.set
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

        YOutputForPDF_.setSize(outputSpeciesIndexes_.size());

        forAll(YOutputForPDF_, kk)
        {
            YOutputForPDF_.set
            (
                kk,
                new scalarField(zArrayInterp_.size(), 0.0)
            );
        }

        YForPDF_.setSize(outputSpeciesIndexes_.size());

        forAll(YForPDF_, kk)
        {
            YForPDF_.set
            (
                kk,
                new scalarField(zArrayInterp_.size(), 0.0)
            );
        }

        RRSpeciesForPDF_.setSize(RRSpeciesIndexes_.size());

        forAll(RRSpeciesForPDF_, kk)
        {
            RRSpeciesForPDF_.set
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

void RIF::weigthingFactorsForInterpolation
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
        &&
        mag(deltaZ) > SMALL
    )
    {
        f1 = -(Zi - Zpar[ZcloseLabel])/deltaZ;
        f2 = (Zi - Zpar[ZneighbourLabel])/deltaZ;
        f1 = max(0.0, min(f1, 1.0));
        f2 = max(0.0, min(f2, 1.0));
    }

}

label RIF::getClosestIndex(const scalar& Zi, const SortableList<scalar>& Zsort) const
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


void RIF::setVirtualFuelIndexes(const wordList& allSpecies, const wordList& speciesToIntegrate, const word& fuelName)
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

    if(fuelIndexCFD_ == h2IndexCFD_)
    {
        hydrogenVirtualFuel_ = true;

        Info << "Hydrogen fuel detected" << endl;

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

    outputSpeciesIndexes_.setSize(speciesToIntegrate.size(), -1);

    forAll(Y_, kk)
    {
        forAll(outputSpeciesIndexes_, jj)
        {
            if(speciesToIntegrate[jj] == Y_[kk].name())
            {
                outputSpeciesIndexes_[jj] = kk;
            }
        }
    }

    forAll(outputSpeciesIndexes_, kk)
    {
        Info << "output name = " << Y_[outputSpeciesIndexes_[kk]].name() << ", index = " << outputSpeciesIndexes_[kk] << endl;
    }

    forAll(outputSpeciesIndexes_, jj)
    {
        if(outputSpeciesIndexes_[jj] == -1)
        {
            FatalErrorIn("Cannot find species called") << speciesToIntegrate[jj] << " check your output species" << abort(FatalError);
        }
    }

}


void RIF::setRRCFDIndexes(const wordList& RRSpecies)
{

    RRSpeciesIndexes_.setSize(RRSpecies.size(), -1);

    forAll(Y_, kk)
    {
        forAll(RRSpeciesIndexes_, jj)
        {
            if(RRSpecies[jj] == Y_[kk].name())
            {
                RRSpeciesIndexes_[jj] = kk;
            }
        }
    }

    forAll(RRSpeciesIndexes_, kk)
    {
        Info << "RR name = " << Y_[RRSpeciesIndexes_[kk]].name() << ", index = " << RRSpeciesIndexes_[kk] << endl;
    }

    forAll(RRSpeciesIndexes_, jj)
    {
        if(RRSpeciesIndexes_[jj] == -1)
        {
            FatalErrorIn("Cannot find species called") << RRSpecies[jj] << " check your output species" << abort(FatalError);
        }
    }

    RRSpecies_.setSize(RRSpeciesIndexes_.size());

    forAll(RRSpecies_, ns)
    {
        RRSpecies_.set
        (
            ns,
            new volScalarField
            (
                IOobject
                (
                    "RR" + Y_[ns].name() + Foam::name(flameletIndex_),
                    regionMesh().time().timeName(),
                    regionMesh(),
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE//,
                ),
                regionMesh(),
                dimensionedScalar("zero", dimMass/dimVolume/dimTime, 0.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );

    }

}


void RIF::checkSpecies()
{

    {
/*
        List<List<specieElement> > specieComp(Y_.size());
        speciesTable speciesTab = thermo_.composition().species();
        chemkinReader tchemRead(thermo_, speciesTab);

        const HashTable<List<specieElement> >& specComp(tchemRead.specieComposition());
        forAll(specieComp,i)
        {
            specieComp[i] = specComp[Y_[i].name()];
        }
*/

        const basicSpecieMixture& composition = thermo_.composition();

        const HashTable<List<specieElement>>& specComp =
            dynamicCast<const multiComponentMixture<gasHThermoPhysics>&>(thermo_)
           .specieComposition();

        List<List<specieElement> > specieComp(Y_.size());

        forAll(specieComp, i)
        {
            specieComp[i] = specComp[this->Y()[i].member()];
        }


        wordList elementNames(4);

        {
            elementNames[0] = "H";
            elementNames[1] = "C";
            elementNames[2] = "O";
            elementNames[3] = "N";
        }

        forAll(spInfo_, kk)
        {
            spInfo_.set
            (
                kk,
                new scalarField(4, 0.0)
            );
        }

        forAll(Y_, i)
        {
            for(label k = 0; k < 4; k++)
            {
                spInfo_[i][k] = 0.0;
            }
        }

        forAll(Y_, i)
        {
            forAll(elementNames, en)
            {
                forAll(specieComp[i], kk)
                {
                    const specieElement& curElement = specieComp[i][kk];

                    if(curElement.name() == elementNames[en])
                    {
                        spInfo_[i][en] = specieComp[i][kk].nAtoms();
                    }
                }
            }
        }

    }


    if(chemistry_.found("speciesToIntegrate"))
    {
       speciesToIntegrate_ = wordList(chemistry_.lookup("speciesToIntegrate"));
    }
    else
    {
        forAll(Y_, i)
        {
            integrateSpecies_[i] = true;
        }
        Info << "RIF combustion model will make PDF integration for all the chemical species" << endl;
        return;
    }

    forAll(speciesToIntegrate_, i)
    {
        if(!thermo_.composition().contains(speciesToIntegrate_[i]))
        {
            FatalErrorIn("RIF::checkSpecies() ") << "Species called " << speciesToIntegrate_[i] << " not found in composition" << abort(FatalError);
        }
    }

    bool foundInert = false;


    forAll(speciesToIntegrate_, j)
    {
        if(speciesToIntegrate_[j] == inertSpecie_)
        {
            foundInert = true;
        }
    }

    if(!foundInert)
    {
        FatalErrorIn("RIF::checkSpecies()") << "Cannot find inert specie between the ones that have to be integrated" << abort(FatalError);
    }

    forAll(Y_, i)
    {
        forAll(speciesToIntegrate_, j)
        {
            if(Y_[i].name() == speciesToIntegrate_[j])
            {
                integrateSpecies_[i] = true;
            }
        }
    }

}

void RIF::checkBoundaries()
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

    if(regionMesh().boundaryMesh().findPatchID(airInletName_) > -1)
    {

//        Pout << "FOUND AIR" << endl;

        airInletIndex_ = regionMesh().boundaryMesh().findPatchID(airInletName_);

        if(regionMesh().boundary()[airInletIndex_].size() > 0)
        {
//            Pout << "initializing air" << endl;
            forAll(Y0air_, kk)
            {
                Y0air_[kk] = Y()[kk].boundaryField()[airInletIndex_][0];
            }
        }
    }

    if(regionMesh().boundaryMesh().findPatchID(fuelInletName_) > -1)
    {

//        Pout << "FOUND FUEL" << endl;

        fuelInletIndex_ = regionMesh().boundaryMesh().findPatchID(fuelInletName_);

        if(regionMesh().boundary()[fuelInletIndex_].size() > 0)
        {
//            Pout << "initializing fuel" << endl;
            forAll(Y0fuel_, kk)
            {
                Y0fuel_[kk] = Y()[kk].boundaryField()[fuelInletIndex_][0];
            }
        }
    }

//    Pout << "pre reduce" << endl;

    forAll(Y(), kk)
    {
        reduce(Y0air_[kk],sumOp<scalar>());
        reduce(Y0fuel_[kk],sumOp<scalar>());
    }

//    Info << "Y0air = " << Y0air_ << endl;
//    Info << "Y0fuel = " << Y0fuel_ << endl;

}

void RIF::setRR()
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
                    "RR(" + this->Y_[i].name() + ')'+"RIF",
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
                    "flameletRR(" + this->Y_[i].name() + ')'+"RIF",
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

void RIF::setGasProperties()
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

label RIF::nSpecie() const
{
    return Y_.size();
}

void RIF::setParallelVectors()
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

    //Info << "outputSpeciesIndexes_ = " << outputSpeciesIndexes_.size() << endl;

    YOutputPar_.setSize(outputSpeciesIndexes_.size());

    forAll(YOutputPar_, kk)
    {
        YOutputPar_.set
        (
            kk,
            new scalarField(globalZMeshSize, 0.0)
        );
    }

    RRSpeciesPar_.setSize(RRSpeciesIndexes_.size());

    forAll(RRSpeciesPar_, kk)
    {
        RRSpeciesPar_.set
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

        YOutputForPDF_.setSize(outputSpeciesIndexes_.size());
        YForPDF_.setSize(Y_.size());
        RRSpeciesForPDF_.setSize(RRSpeciesIndexes_.size());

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

        forAll(RRSpeciesForPDF_, kk)
        {
            RRSpeciesForPDF_.set
            (
                kk,
                new scalarField(zArrayInterp_.size(), 0.0)
            );
        }

        sootForPDF_.setSize(zArrayInterp_.size(), 0.0);
        nsootForPDF_.setSize(zArrayInterp_.size(), 0.0);
        fvForPDF_.setSize(zArrayInterp_.size(), 0.0);
        RRNOForPDF_.setSize(zArrayInterp_.size(), 0.0);
        RRNO2ForPDF_.setSize(zArrayInterp_.size(), 0.0);
        RRN2OForPDF_.setSize(zArrayInterp_.size(), 0.0);

    }

}

void RIF::updateParallelVectors()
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

        YOutputPar_.setSize(outputSpeciesIndexes_.size());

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
        YOutputForPDF_.setSize(outputSpeciesIndexes_.size());

        forAll(YOutputForPDF_, kk)
        {
            YOutputForPDF_.set
            (
                kk,
                new scalarField(zArrayInterp_.size(), 0.0)
            );
        }
    }

    if(RRSpeciesPar_.size() == 0)
    {
        RRSpeciesPar_.setSize(RRSpeciesIndexes_.size());

        forAll(RRSpeciesPar_, kk)
        {
            RRSpeciesPar_.set
            (
                kk,
                new scalarField(globalZMeshSize, 0.0)
            );
        }
    }

    if(RRSpeciesForPDF_.size() == 0)
    {
        RRSpeciesForPDF_.setSize(RRSpeciesIndexes_.size());

        forAll(RRSpeciesForPDF_, kk)
        {
            RRSpeciesForPDF_.set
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

        forAll(RRSpeciesPar_, kk)
        {
            scalarField& RRpari = RRSpeciesPar_[kk];
            RRpari[j] = 0;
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

        RRNOPar_[j] = RRNO_[curCellZ];
        RRNO2Par_[j] = RRNO2_[curCellZ];
        RRN2OPar_[j] = RRN2O_[curCellZ];

        forAll(RRSpeciesPar_, kk)
        {
            scalarField& RRpari = RRSpeciesPar_[kk];
            RRpari[j] = RRSpecies_[kk][curCellZ];
        }

        curCellZ++;
    }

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

    for(label kk = 0; kk < outputSpeciesIndexes_.size(); kk++)
    {
        YOutputPar_[kk] = Ypar_[outputSpeciesIndexes_[kk]];
    }

    forAll(RRSpeciesPar_, kk)
    {
        reduce(RRSpeciesPar_[kk], sumOp<scalarField>());
    }

/*
    forAll(RRSpeciesPar_, kk)
    {
        Info << "species updated RRSpeciesPar, max: " << max(RRSpeciesPar_[kk]) << ", min: " << min(RRSpeciesPar_[kk]) << endl;
    }
*/

}


void RIF::updateInterpolationVectors()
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

    scalarField YOutputInterpFuel(outputSpeciesIndexes_.size(), 0.0);
    scalarField YOutputInterpOxi(outputSpeciesIndexes_.size(), 0.0);

    scalarField YInterpFuel(Y_.size(), 0.0);
    scalarField YInterpOxi(Y_.size(), 0.0);

    scalarField RRSpeciesInterpFuel(RRSpeciesIndexes_.size(), 0.0);
    scalarField RRSpeciesInterpOxi(RRSpeciesIndexes_.size(), 0.0);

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
            YOutputInterpFuel[fi] = Y_[outputSpeciesIndexes_[fi]].boundaryField()[fuelInletIndex_][0];
        }

        forAll(YInterpFuel, fi)
        {
            YInterpFuel[fi] = Y_[fi].boundaryField()[fuelInletIndex_][0];
        }

        RRNOInterpFuel = RRNO_.boundaryField()[fuelInletIndex_][0];
        RRNO2InterpFuel = RRNO2_.boundaryField()[fuelInletIndex_][0];
        RRN2OInterpFuel = RRN2O_.boundaryField()[fuelInletIndex_][0];

        forAll(RRSpeciesInterpFuel, fi)
        {
            RRSpeciesInterpFuel[fi] = RRSpecies_[fi].boundaryField()[fuelInletIndex_][0];
        }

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
            YOutputInterpOxi[fi] = Y_[outputSpeciesIndexes_[fi]].boundaryField()[airInletIndex_][0];
        }

        forAll(YInterpOxi, fi)
        {
            YInterpOxi[fi] = Y_[fi].boundaryField()[airInletIndex_][0];
        }

        RRNOInterpOxi = RRNO_.boundaryField()[airInletIndex_][0];
        RRNO2InterpOxi = RRNO2_.boundaryField()[airInletIndex_][0];
        RRN2OInterpOxi = RRN2O_.boundaryField()[airInletIndex_][0];

        forAll(RRSpeciesInterpOxi, fi)
        {
            RRSpeciesInterpOxi[fi] = RRSpecies_[fi].boundaryField()[airInletIndex_][0];
        }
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

    reduce(RRSpeciesInterpFuel, sumOp<scalarField>());
    reduce(RRSpeciesInterpOxi, sumOp<scalarField>());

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
        YOutputInterp_.setSize(outputSpeciesIndexes_.size());

        forAll(YOutputInterp_, kk)
        {
            YOutputInterp_.set
            (
                kk,
                new scalarField(Zsort_.size()+2, 0.0)
            );
        }
    }

    if(RRSpeciesInterp_.size() == 0)
    {
        RRSpeciesInterp_.setSize(RRSpeciesIndexes_.size());

        forAll(RRSpeciesInterp_, kk)
        {
            RRSpeciesInterp_.set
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

    forAll(RRSpeciesInterp_, fi)
    {
        RRSpeciesInterp_[fi][0] = RRSpeciesInterpOxi[fi];
        RRSpeciesInterp_[fi][RRSpeciesInterp_[fi].size() - 1] = RRSpeciesInterpFuel[fi];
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

        forAll(RRSpeciesInterp_, fi)
        {
            RRSpeciesInterp_[fi][iz+1] = RRSpeciesPar_[fi][curIndex];
        }

        sootInterp_[iz+1] = sootPar_[curIndex];
        nsootInterp_[iz+1] = nsootPar_[curIndex];
        fvInterp_[iz+1] = fvPar_[curIndex];
        RRNOInterp_[iz+1] = RRNOPar_[curIndex];
        RRNO2Interp_[iz+1] = RRNO2Par_[curIndex];
        RRN2OInterp_[iz+1] = RRN2OPar_[curIndex];

    }

    Info << "zInterp_ size = " << zInterp_.size()
        << ", zArrayInterp_.size()  = " << zArrayInterp_.size()
        << ", virtualFuelZInterp_.size() = " << virtualFuelZInterp_.size() << endl;

//    Info << "update::6" << endl;

    if(useInterpolationForBetaPDFIntegration_ || correctMeshError_)
    {


        if(YOutputForPDF_.size() == 0)
        {
            YOutputForPDF_.setSize(outputSpeciesIndexes_.size());

            forAll(YOutputForPDF_, kk)
            {
                YOutputForPDF_.set
                (
                    kk,
                    new scalarField(zArrayInterp_.size(), 0.0)
                );
            }
        }

        if(RRSpeciesForPDF_.size() == 0)
        {
            RRSpeciesForPDF_.setSize(RRSpeciesIndexes_.size());

            forAll(RRSpeciesForPDF_, kk)
            {
                RRSpeciesForPDF_.set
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
            virtualH2OZForPDF_[izi] = interpolateXY(zArrayInterp_[izi], zInterp_, virtualH2OZInterp_);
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

            forAll(RRSpeciesForPDF_, ns)
            {
                RRSpeciesForPDF_[ns][izi] = interpolateXY(zArrayInterp_[izi], zInterp_, RRSpeciesInterp_[ns]);
            }

            if(integrateSootInBetaPDF_)
            {
                sootForPDF_[izi] = interpolateXY(zArrayInterp_[izi], zInterp_, sootInterp_);
                nsootForPDF_[izi] = interpolateXY(zArrayInterp_[izi], zInterp_, nsootInterp_);
                fvForPDF_[izi] = interpolateXY(zArrayInterp_[izi], zInterp_, fvInterp_);
            }

            RRNOForPDF_[izi] = interpolateXY(zArrayInterp_[izi], zInterp_, RRNOInterp_);
            RRNO2ForPDF_[izi] = interpolateXY(zArrayInterp_[izi], zInterp_, RRNO2Interp_);
            RRN2OForPDF_[izi] = interpolateXY(zArrayInterp_[izi], zInterp_, RRN2OInterp_);

        }

    }

    Info << "zArrayInterp_.size() = " << zArrayInterp_.size() << ", Z = 0  : " <<  zArrayInterp_[0] << ", Z = 1  : " <<  zArrayInterp_[zArrayInterp_.size() - 1] << endl;

}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace surfaceFilmModels
} // End namespace regionModels
} // End namespace Foam

// ************************************************************************* //

