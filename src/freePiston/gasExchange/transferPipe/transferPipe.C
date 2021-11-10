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

#include "transferPipe.H"
#include "cyclicFvPatch.H"
#include "wedgeFvPatch.H"


// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //


Foam::transferPipe::transferPipe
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
    d_(readScalar(dict.lookup("L"))),
    cylFlowC_(engineTime_, dict.subDict("cylFlowC")),
    cylFlowE_(engineTime_, dict.subDict("cylFlowE")),
    thermo_(thermo),
    p_(readScalar(dict.lookup("p0"))),
    T_(readScalar(dict.lookup("T0"))),
    Y_(thermo.composition().Y().size()),
    inertSpecies_(dict.lookup("inertSpecies")),
    gasProperties_(Y_.size()),
    cellZoneNameC_(dict.lookup("cellZoneNameC")),
    cellZoneNameE_(dict.lookup("cellZoneNameE"))

{

    pipeVolume_ = constant::mathematical::pi * sqr(d_) / 4.0 * L_;
    dictionary initialComposition(dict.subDict("initialComposition"));

    forAll(thermo_.composition().Y(), ns)
    {
        word YiName = thermo.composition().Y()[ns].name();
        Y_[ns] = readScalar(initialComposition.lookup(YiName));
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
        mixture += Y_[i] / gasProperties_[i].W() * gasProperties_[i];
    }

    h_ = mixture.Hs(p_, T_);
    mass_ = p_ * pipeVolume_ / mixture.R() / T_;

    Info << "Initial pipe mass : " << mass_ << " kg" << endl;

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

}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::transferPipe::~transferPipe()
{}

void Foam::transferPipe::update(gasExchangeSystem& gExh)
{

    Info << "Updating pipe thermodynamic conditions, cellZones = " << cellZoneNameC_ << " and " << cellZoneNameE_ << endl;

    scalar deltaT = engineTime_.deltaTValue();

    label cellZoneIndexC = mesh_.cellZones().findZoneID(cellZoneNameC_);
    label cellZoneIndexE = mesh_.cellZones().findZoneID(cellZoneNameE_);

    if
    (
        (cellZoneIndexC > -1) && (cellZoneIndexE > -1)
    )
    {

        scalarField miPipe = mass_*Y_;

        const volScalarField& p = thermo_.p();

        const volScalarField& T = thermo_.T();

        const volScalarField& rho =  mesh_.lookupObject<volScalarField>("rho");

        const volScalarField& hs =  mesh_.lookupObject<volScalarField>("h");

        // compressor cylinder

        scalarField miC(thermo_.composition().Y().size(), 0.0);

        scalar pCylC = 0;
        scalar tCylC = 0;
        scalar hsCylC = 0;

        scalar vZoneC = 0;

        forAll(mesh_.cellZones()[cellZoneIndexC], czi)
        {

            label celli = mesh_.cellZones()[cellZoneIndexC][czi];

            pCylC += p[celli]*mesh_.V()[celli];
            tCylC += T[celli]*mesh_.V()[celli];
            hsCylC += hs[celli]*mesh_.V()[celli];

            vZoneC += mesh_.V()[celli];

            forAll(thermo_.composition().Y(), ns)
            {
                miC[ns] += rho[celli]*thermo_.composition().Y()[ns][celli]*mesh_.V()[celli];
            }

        }

        pCylC /= vZoneC;
        tCylC /= vZoneC;
        hsCylC /= vZoneC;

        scalar mTotC = sum(miC);

        scalarField yiC = miC/mTotC;

        forAll(yiC, i)
        {
            Info << "name: " << name_ << ", yiC " << thermo_.composition().Y()[i].name() << " = " << yiC[i] << endl;
        }

        gasHThermoPhysics mixture = 0.0 * gasProperties_[0];
        forAll(yiC, i)
        {
            mixture += yiC[i] / gasProperties_[i].W() * gasProperties_[i];
        }

        scalar kCylC = mixture.Cp(pCylC, tCylC)/mixture.Cv(pCylC, tCylC);

        scalar RCylC = mixture.R();

        // compressor cylinder

        scalarField miE(thermo_.composition().Y().size(), 0.0);

        scalar pCylE = 0;
        scalar tCylE = 0;
        scalar hsCylE = 0;

        scalar vZoneE = 0;

        forAll(mesh_.cellZones()[cellZoneIndexE], czi)
        {

            label celli = mesh_.cellZones()[cellZoneIndexE][czi];

            pCylE += p[celli]*mesh_.V()[celli];
            tCylE += T[celli]*mesh_.V()[celli];
            hsCylE += hs[celli]*mesh_.V()[celli];

            vZoneE += mesh_.V()[celli];

            forAll(thermo_.composition().Y(), ns)
            {
                miE[ns] += rho[celli]*thermo_.composition().Y()[ns][celli]*mesh_.V()[celli];
            }

        }

        pCylE /= vZoneE;
        tCylE /= vZoneE;
        hsCylE /= vZoneE;

        scalar mTotE = sum(miE);

        scalarField yiE = miE/mTotE;

        forAll(yiE, i)
        {
            Info << "name: " << name_ << ", yiE " << thermo_.composition().Y()[i].name() << " = " << yiE[i] << endl;
        }

        mixture = 0.0 * gasProperties_[0];
        forAll(yiE, i)
        {
            mixture += yiE[i] / gasProperties_[i].W() * gasProperties_[i];
        }

        scalar kCylE = mixture.Cp(pCylE, tCylE)/mixture.Cv(pCylE, tCylE);

        scalar RCylE = mixture.R();

        // pipe conditions

        mixture = 0.0 * gasProperties_[0];

        forAll(yiC, i)
        {
            mixture += Y_[i] / gasProperties_[i].W() * gasProperties_[i];
        }

        scalar kPipe = mixture.Cp(p_,T_)/mixture.Cv(p_,T_);
        scalar RPipe = mixture.R();

        scalar mfrCylC = cylFlowC_.flowRate
        (
            pCylC,
            tCylC,
            kCylC,
            RCylC,
            p_,
            T_,
            kPipe,
            RPipe,
            engineTime_.theta(),
            name_
        );

        scalar mfrCylE = cylFlowE_.flowRate
        (
            pCylE,
            tCylE,
            kCylE,
            RCylE,
            p_,
            T_,
            kPipe,
            RPipe,
            engineTime_.theta(),
            name_
        );

        Info << "name: " << name_
                << ", mfrCylE = " << mfrCylE
                << ", mfrCylC = " << mfrCylC
                << ", p = " << p_
                << ", pCylE = " << pCylE
                << ", pCylC = " << pCylC
                << ", mass = " << mass_
                << endl;

        scalar deltaT = engineTime_.deltaTValue();

        scalar HPipe = mass_ * h_;

        scalar mfr = mfrCylE + mfrCylC;

        mass_ += (mfrCylE + mfrCylC)*deltaT;

        scalar hCylC = 0;
        scalar hCylE = 0;

        scalarField YiCylC(Y_.size(), 0.0);
        scalarField YiCylE(Y_.size(), 0.0);

        if(mfrCylC < 0)
        {
            hCylC = h_ - ::pow(cylFlowC_.valveVel(),2.0)/2.0;
        }
        else
        {
            hCylC = hsCylC - ::pow(cylFlowC_.valveVel(),2.0)/2.0;
        }

        if(mfrCylE < 0)
        {
            hCylE = h_  - ::pow(cylFlowE_.valveVel(),2.0)/2.0;
        }
        else
        {
            hCylE = hsCylE  - ::pow(cylFlowE_.valveVel(),2.0)/2.0;
        }

        if(mfrCylC < 0)
        {
            YiCylC = Y_;
        }
        else
        {
            YiCylC = yiC;
        }

        if(mfrCylE < 0)
        {
            YiCylE = Y_;
        }
        else
        {
            YiCylE = yiE;
        }


        scalar Hnew = HPipe + (mfrCylC * hCylC + mfrCylE * hCylE)*deltaT;
        h_ = Hnew/mass_;

        scalarField miNew(miPipe);

        miNew = miPipe + (mfrCylC * YiCylC + mfrCylE * YiCylE)*deltaT;

        Y_ = miNew/mass_;

        forAll(Y_, ns)
        {
            Info << "name: " << name_ << ", " << thermo_.composition().Y()[ns].name() << " = " << Y_[ns] << endl;
        }


        mixture = 0.0 * gasProperties_[0];

        forAll(yiC, i)
        {
            mixture += Y_[i] / gasProperties_[i].W() * gasProperties_[i];
        }

        T_ = mixture.THs(h_, p_, 1000.0);

        p_ = mass_ * mixture.R() * T_ / pipeVolume_;


        Info << "Time = " << engineTime_.theta() << ", m: " << mass_ << " kg, T: " << T_ << " K, p: " << p_ << endl;

        scalar mfrCylCSec = mfrCylC/nSectors_;
        scalar mfrCylESec = mfrCylE/nSectors_;


        // setting source terms
        forAll(mesh_.cellZones()[cellZoneIndexC], czi)
        {
            label celli = mesh_.cellZones()[cellZoneIndexC][czi];
            //gExh.sMass()[celli] = mfrCylCSec*mesh_.V()[celli]/vZoneC;
            gExh.sMass()[celli] += -mfrCylCSec/vZoneC;

            if(mfrCylC < 0)
            {

                //gExh.sH()[celli] = -mfrCylCSec*mesh_.V()[celli]/vZoneC*h_;
                gExh.sH()[celli] += -mfrCylCSec/vZoneC*h_;

                forAll(Y_, ns)
                {
                    //gExh.sYi()[ns][celli] = -mfrCylCSec*mesh_.V()[celli]/vZoneC*Y_[ns];
                    gExh.sYi()[ns][celli] += -mfrCylCSec/vZoneC*Y_[ns];
                }

            }
            else
            {

                //gExh.sH()[celli] = -mfrCylCSec*mesh_.V()[celli]/vZoneC*hs[celli];
                gExh.sH()[celli] += -mfrCylCSec/vZoneC*hs[celli];

                forAll(Y_, ns)
                {
                    //gExh.sYi()[ns][celli] = -mfrCylCSec*mesh_.V()[celli]/vZoneC*thermo_.composition().Y()[ns][celli];
                    gExh.sYi()[ns][celli] += -mfrCylCSec/vZoneC*thermo_.composition().Y()[ns][celli];
                }

            }

        }

        // setting source terms
        forAll(mesh_.cellZones()[cellZoneIndexE], czi)
        {
            label celli = mesh_.cellZones()[cellZoneIndexE][czi];
            //gExh.sMass()[celli] = mfrCylESec*mesh_.V()[celli]/vZoneE;
            gExh.sMass()[celli] += -mfrCylESec/vZoneE;

            if(mfrCylESec < 0)
            {

                //gExh.sH()[celli] = -mfrCylESec*mesh_.V()[celli]/vZoneE*h_;
                gExh.sH()[celli] += -mfrCylESec/vZoneE*h_;

                forAll(Y_, ns)
                {
                    //gExh.sYi()[ns][celli] = -mfrCylESec*mesh_.V()[celli]/vZoneE*Y_[ns];
                    gExh.sYi()[ns][celli] += -mfrCylESec/vZoneE*Y_[ns];
                }

            }
            else
            {

                //gExh.sH()[celli] = -mfrCylESec*mesh_.V()[celli]/vZoneE*hs[celli];
                gExh.sH()[celli] += -mfrCylESec/vZoneE*hs[celli];

                forAll(Y_, ns)
                {
                    //gExh.sYi()[ns][celli] = -mfrCylESec*mesh_.V()[celli]/vZoneE*thermo_.composition().Y()[ns][celli];
                    gExh.sYi()[ns][celli] += -mfrCylESec/vZoneE*thermo_.composition().Y()[ns][celli];
                }

            }

        }

        // writing output data
        pipeSummary_ << engineTime_.theta() << "\t" //1
                        << mfrCylC << "\t"          //2
                        << mfrCylE << "\t"          //3
                        << p_ << "\t"               //4
                        << T_ << "\t"               //5
                        << mass_ << endl;           //6


    }
    else
    {
        FatalErrorIn("cellZones called ") << cellZoneNameC_ << " or " << cellZoneNameE_ << " not found" << abort(FatalError) << endl;
    }


}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //


// ************************************************************************* //
