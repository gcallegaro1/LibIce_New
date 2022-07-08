/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2013 OpenFOAM Foundation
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

#include "simpleUnsteadyPipe.H"
#include "cyclicFvPatch.H"
#include "wedgeFvPatch.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::simpleUnsteadyPipe::simpleUnsteadyPipe
(
    const engineTime& engineTime,
    const fvMesh& mesh,
    const dictionary& dict,
    const psiReactionThermo& thermo
)
:
    engineTime_(engineTime),
    mesh_(mesh),
    name_(dict.lookup("name")),
    pathFileName_(engineTime.path()),
    pipeSummary_(pathFileName_/name_+".sum"),
    L_(readScalar(dict.lookup("L"))),
    inletOutlet_(dict.subDict("inletOutlet")),
    d_(inletOutlet_.d()),
    cylFlow_(engineTime_, dict.subDict("cylFlow")),
    thermo_(thermo),
    p_(inletOutlet_.pInf(engineTime.theta())),
    T_(inletOutlet_.tInf(engineTime.theta())),
    Y_(thermo.composition().Y().size()),
    Y0_(thermo.composition().Y().size()),
    Yt_(thermo.composition().Y().size()),
    Yt0_(thermo.composition().Y().size()),
//    Ytracers_(thermo.composition().Y().size()),
    inertSpecies_(dict.lookup("inertSpecies")),
    gasProperties_(Y_.size()),
    cellZoneName_(dict.lookup("cellZoneName")),
    nSubCycles_(dict.lookupOrDefault("nSubCycles", 1))

{

/*
    forAll(Ytracers_, ns)
    {
        word fieldName = "Yt"+thermo_.composition().Y()[ns].name();
        const volScalarField& Yi = mesh_.lookupObject<volScalarField>(fieldName);
        Ytracers_.set
        (
            ns,
            Yi
        );
    }
*/

    pipeVolume_ = constant::mathematical::pi * sqr(d_) / 4.0 * L_;
    dictionary initialComposition(dict.subDict("initialComposition"));

    forAll(thermo_.composition().Y(), ns)
    {
        word YiName = thermo.composition().Y()[ns].name();
        Y_[ns] = readScalar(initialComposition.lookup(YiName));
        Y0_[ns] = Y_[ns];
        Yt_[ns] = readScalar(initialComposition.lookup(YiName));
        Yt0_[ns] = Y_[ns];
    }

    forAll(gasProperties_, i)
    {
        gasProperties_.set
        (
            i,
            new gasHThermoPhysics
            (
                thermo_.subDict(thermo_.composition().Y()[i].name())
            )
        );
    }

    gasHThermoPhysics mixture = 0.0 * gasProperties_[0];
    forAll(Y_, i)
    {
        mixture += Y_[i] * gasProperties_[i];
    }

    h_ = mixture.Hs(p_, T_);

    T_ = mixture.THs(h_, p_, 1000.0);

    Info << "THS = " << T_ << endl;


    mass_ = p_ * pipeVolume_ / mixture.R() / T_;

    Info << "R mix = " << mixture.R() << endl;

    h0_ = h_;

    scalar angleOfSector = 0;

    bool foundCyclics = false;

    forAll(mesh_.boundary(), patchi)
    {
        if(!foundCyclics && isA<cyclicFvPatch>(mesh_.boundary()[patchi]) && (mesh_.boundary()[patchi].size() > 0) )
        {
            foundCyclics = true;
            if(mesh_.boundary()[patchi].size() > 0)
            {
                vector n = mesh_.boundary()[patchi].Sf()[0];
                n /= mag(n);
                angleOfSector = 2.0 * ::acos(mag(n.y()));
            }
        }
    }

    forAll(mesh_.boundary(), patchi)
    {
        if(!foundCyclics && isA<wedgeFvPatch>(mesh_.boundary()[patchi]))
        {
            foundCyclics = true;
            if(mesh_.boundary()[patchi].size() > 0)
            {
                vector n = mesh_.boundary()[patchi].Sf()[0];
                n /= mag(n);
                angleOfSector = 2.0 * ::acos(mag(n.y()));
            }
        }
    }

    reduce(foundCyclics, orOp<bool>());

    if(!foundCyclics)
    {
        angleOfSector = constant::mathematical::pi;
    }

    reduce(angleOfSector, maxOp<scalar>());

    Info << "Computed angle of sector is = " << 180.0 * angleOfSector / constant::mathematical::pi << endl;

    nSectors_ = 2.0 * constant::mathematical::pi / angleOfSector;

    Info << "Mesh represents 1/" << nSectors_ << " of the combustion chamber" << endl;

    /*
    // writing output data
    pipeSummary_ << engineTime_.theta() << "\t"     // 1
                    << 0.0 << "\t"               // 2
                    << 0.0 << "\t"              // 3
                    << p_ << "\t"                   // 4
                    << T_ << "\t"                   // 5
                    << mass_ << endl;               // 6
    */


    Info << "name: " << name_ << ", R = " << mixture.R() << ", h = " << h_ << ", T = " << T_  << ", m = " << mass_ << endl;

}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::simpleUnsteadyPipe::~simpleUnsteadyPipe()
{}

void Foam::simpleUnsteadyPipe::update(gasExchangeSystem& gExh)
{

    PtrList<volScalarField> Ytracers_(Y_.size());    
    
    forAll(Ytracers_, ns)
    {
        word fieldName = "Yt"+thermo_.composition().Y()[ns].name();
        const volScalarField& Yi = mesh_.lookupObject<volScalarField>(fieldName);
        Ytracers_.set
        (
            ns,
            Yi
        );
    }


    Info << "Updating pipe thermodynamic conditions, cellZone = " << cellZoneName_ << endl;

    scalar deltaT = engineTime_.deltaTValue();

    label cellZoneIndex = mesh_.cellZones().findZoneID(cellZoneName_);

    if(cellZoneIndex > -1)
    {

        deltaT /= nSubCycles_;

        for(label nt = 0; nt < nSubCycles_; nt++)
        {

            scalarField miPipe = mass_*Y_;

            const volScalarField& p = thermo_.p();

            const volScalarField& T = thermo_.T();

            const volScalarField& rho =  mesh_.lookupObject<volScalarField>("rho");

            const volScalarField& hs =  mesh_.lookupObject<volScalarField>("h");

            scalarField mi(thermo_.composition().Y().size(), 0.0);
            scalarField mti(thermo_.composition().Y().size(), 0.0);

            scalar pCyl = 0;
            scalar tCyl = 0;
            scalar hsCyl = 0;

            scalar vZone = 0;

            forAll(mesh_.cellZones()[cellZoneIndex], czi)
            {

                label celli = mesh_.cellZones()[cellZoneIndex][czi];

                pCyl += p[celli]*mesh_.V()[celli];
                tCyl += T[celli]*mesh_.V()[celli];
                hsCyl += hs[celli]*mesh_.V()[celli];

                vZone += mesh_.V()[celli];

                forAll(thermo_.composition().Y(), ns)
                {
                    mi[ns] += rho[celli]*thermo_.composition().Y()[ns][celli]*mesh_.V()[celli];
                    mti[ns] += rho[celli]*Ytracers_[ns][celli]*mesh_.V()[celli];
                }

            }

            pCyl /= vZone;
            tCyl /= vZone;
            hsCyl /= vZone;

            scalar mTot = sum(mi);

            scalarField yi = mi/mTot;

            scalar mtTot = sum(mti);

            scalarField yti = mti/mtTot;


            gasHThermoPhysics mixture = 0.0 * gasProperties_[0];
            forAll(yi, i)
            {
                mixture += yi[i] * gasProperties_[i];
            }

            scalar kCyl = mixture.Cp(pCyl, tCyl)/mixture.Cv(pCyl, tCyl);

            scalar RCyl = mixture.R();

            mixture = 0.0 * gasProperties_[0];

            forAll(yi, i)
            {
                mixture += Y_[i] * gasProperties_[i];
            }

            scalar kPipe = mixture.Cp(p_,T_)/mixture.Cv(p_,T_);
            scalar RPipe = mixture.R();

            Info << "name: " << name_ << ", pre mfrCyl" << endl;

            scalar mfrCyl = cylFlow_.flowRate
            (
                pCyl,
                tCyl,
                kCyl,
                RCyl,
                p_,
                T_,
                kPipe,
                RPipe,
                engineTime_.theta(),
                name_
            );

            Info << "name: " << name_ << ", post mfrCyl. pCyl = " << pCyl
                    << ", tCyl = " << tCyl
                    << ", p_ = " << p_
                    << ", T = " << T_
                    << ", pInf = " << inletOutlet_.pInf(engineTime_.theta())
                    << ", T = " << T_
                    << ", mass = " << mass_
                    << endl;

            scalar mfrPipe = inletOutlet_.flowRate
            (
                engineTime_.theta(),
                p_,
                T_,
                kPipe,
                RPipe
            );

            //mfrPipe = -mfrCyl;

            Info << "Time = " << engineTime_.theta() << ", name: " << name_
                    << ", m' pipe = " << mfrPipe
                    << ", m' cyl = " << mfrCyl
                    << ", p_ = " << p_
                    << ", pCyl = " << pCyl
                    << endl;

            scalar deltaT = engineTime_.deltaTValue() / nSubCycles_;

            scalarField miNew(mass_*Y_);
            scalarField mtiNew(mass_*Yt_);

            scalar HPipe = mass_ * h_;

            scalar mfr = mfrPipe + mfrCyl;

            scalar massOld = mass_;
            mass_ += (mfrPipe + mfrCyl)*deltaT;

            scalar hCyl = 0;
            scalar hPipe = 0;

            scalarField YiCyl(Y_.size(), 0.0);
            scalarField YtiCyl(Y_.size(), 0.0);
            scalarField YiPipe(Y_.size(), 0.0);
            scalarField YtiPipe(Y_.size(), 0.0);
            

            if(mfrCyl < 0)
            {
                hCyl = h_ - ::pow(cylFlow_.valveVel(),2.0)/2.0;
                //hCyl = h_ ;
            }
            else
            {
                hCyl = hsCyl - ::pow(cylFlow_.valveVel(),2.0)/2.0;
                //hCyl = hsCyl ;
            }

            if(mfrPipe < 0)
            {
                hPipe = h_;
            }
            else
            {
                hPipe = h0_;
            }

            if(mfrCyl < 0)
            {
                YiCyl = Y_;
                YtiCyl = Yt_;
            }
            else
            {
                YiCyl = yi;
                YtiCyl = yti;
            }

            if(mfrPipe < 0)
            {
                YiPipe = Y_;
                YtiPipe = Yt_;
            }
            else
            {
                YiPipe = Y0_;
                YtiPipe = Y0_;
            }

            scalar Hnew = HPipe + (mfrCyl * hCyl + mfrPipe * hPipe)*deltaT;
            h_ = Hnew/mass_;

    /*
            // implicit enthalpy calculation...
            {
                if(mfrPipe < 0 && mfrCyl < 0)
                {
                    // mass leaving the pipe in both directions
                    scalar A = (mass_/deltaT) - mfrPipe - mfrCyl;
                    scalar B = massOld*h_;

                    h_ = B/A;

                }
                if(mfrPipe >= 0 && mfrCyl >= 0)
                {
                    // mass entering the pipe in both directions
                    scalar Hnew = HPipe + (mfrCyl * hCyl + mfrPipe * hPipe)*deltaT;
                    h_ = Hnew/mass_;
                }
                if(mfrPipe < 0 && mfrCyl >=0)
                {
                    // mass leaving the pipe in both directions
                    scalar A = (mass_/deltaT) - mfrPipe ;
                    scalar B = massOld*h_ + mfrCyl;
                    h_ = B/A;
                }
                if(mfrPipe >= 0 && mfrCyl <0)
                {
                    // mass leaving the pipe in both directions
                    scalar A = (mass_/deltaT) - mfrCyl;
                    scalar B = massOld*h_ + mfrPipe;
                    h_ = B/A;
                }


            }
    */

            miNew = miNew + (mfrCyl * YiCyl + mfrPipe * YiPipe)*deltaT;
            mtiNew = mtiNew + (mfrCyl * YiCyl + mfrPipe * YiPipe)*deltaT;

            Y_ = miNew/mass_;
            Yt_ = mtiNew/mass_;

            Info << "updated, Y = " << Y_ << endl;
            Info << "updated, Yt = " << Yt_ << endl;

            forAll(Y_, ns)
            {
                Info << "name: " << name_ << ", "
                    << thermo_.composition().Y()[ns].name() << " = " << Y_[ns]
                    << ", yiCyl = " << YiCyl[ns] << ", yiPipe = " << YiPipe[ns] << endl;
            }


            mixture = 0.0 * gasProperties_[0];

            forAll(yi, i)
            {
                mixture += Y_[i] * gasProperties_[i];
            }


            T_ = mixture.THs(h_, p_, 1000.0);

            Info << "name: " << name_ << ", R = " << mixture.R() << ", h = " << h_ << ", T = " << T_ << endl;

            p_ = mass_ * mixture.R() * T_ / pipeVolume_;


            Info << "Time = " << engineTime_.theta() << ", m: " << mass_ << " kg, T: " << T_ << " K, p: " << p_ << endl;
            Info << "TCyl = " << tCyl << ", tPipe = " << T_  << ", PCyl = " << pCyl << ", pPipe = " << p_ << endl;

            scalar mfrCylSec = mfrCyl/nSectors_;

            if(mfrCylSec > 0)
            {
                forAll(Y_, ns)
                {
                    Info << "negative mfr, Yi = " << thermo_.composition().Y()[ns][0] << ", Yt = " << Ytracers_[ns][0] << endl;
                }
            }
            else if(mfrCylSec < 0)
            { 
                forAll(Y_, ns)
                {
                    Info << "positive mfr, Yi = " << thermo_.composition().Y()[ns][0] << ", Yt = " << Ytracers_[ns][0] << endl;
                }
            }

            // setting source terms
            forAll(mesh_.cellZones()[cellZoneIndex], czi)
            {
                label celli = mesh_.cellZones()[cellZoneIndex][czi];
                //gExh.sMass()[celli] = -mfrCylSec*mesh_.V()[celli]/vZone;
                gExh.sMass()[celli] += -mfrCylSec/vZone;

                if(mfrCylSec < 0)
                {

                    //gExh.sH()[celli] = -mfrCylSec*mesh_.V()[celli]/vZone*h_;
                    gExh.sH()[celli] += -mfrCylSec/vZone*h_;

                    forAll(Y_, ns)
                    {
                        //gExh.sYi()[ns][celli] = -mfrCylSec*mesh_.V()[celli]/vZone*Y_[ns];
                        gExh.sYi()[ns][celli] += -mfrCylSec/vZone*Y_[ns];
                        gExh.sYti()[ns][celli] += -mfrCylSec/vZone*Yt_[ns];                        
                    }

                }
                else
                {
                    

                    //gExh.sH()[celli] = -mfrCylSec*mesh_.V()[celli]/vZone*hs[celli];
                    gExh.sH()[celli] += -mfrCylSec/vZone*hs[celli];

                    
                    forAll(Y_, ns)
                    {

                        //gExh.sYi()[ns][celli] = -mfrCylSec*mesh_.V()[celli]/vZone*thermo_.composition().Y()[ns][celli];
                        gExh.sYi()[ns][celli] += -mfrCylSec/vZone*thermo_.composition().Y()[ns][celli];
                        gExh.sYti()[ns][celli] += -mfrCylSec/vZone*Ytracers_[ns][celli];
                    }

                }

            }

            Info << "simpleUnsteadyPipe: max(sMass) = " << max(gExh.sMass()) << ", min(sMass) = " << min(gExh.sMass()) << endl;


            // writing output data
            pipeSummary_ << engineTime_.theta() << "\t"     // 1
                            << mfrCyl << "\t"               // 2
                            << mfrPipe << "\t"              // 3
                            << p_ << "\t"                   // 4
                            << inletOutlet_.pInf(engineTime_.theta()) << "\t"                   // 5
                            << T_ << "\t"                   // 6
                            << inletOutlet_.tInf(engineTime_.theta()) << "\t"                   // 7
                            << mass_ << "\t"               // 8
                            << mfrCyl << "\t"               // 9
                            << mfrPipe << "\t"              // 10
                            << endl;
        }

    }
    else
    {
        FatalErrorIn("cellZone called ") << cellZoneName_ << " not found" << abort(FatalError) << endl;
    }

}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //


// ************************************************************************* //
