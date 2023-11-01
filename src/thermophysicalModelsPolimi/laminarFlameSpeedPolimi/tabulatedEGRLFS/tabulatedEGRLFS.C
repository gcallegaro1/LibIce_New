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

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(tabulatedEGRLFS, 0);

addToRunTimeSelectionTable
(
    laminarFlameSpeed,
    tabulatedEGRLFS,
    dictionary
);

const label tabulatedEGRLFS::nDimensions_(4);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

tabulatedEGRLFS::tabulatedEGRLFS
(
    const dictionary& dict,
    const volScalarField& Tu,
    const volScalarField& p,
    const volScalarField& Z  
)
:
    laminarFlameSpeed(dict, Tu, p, Z),

    coeffsDict_(dict.subDict(typeName + "Coeffs").subDict(fuel_)),

    masterDir_(fileName(coeffsDict_.lookup("masterDir")).expand()),
    tableName_(coeffsDict_.lookup("tableName")),
    LFSlibraryPath_(fileName(masterDir_/tableName_)),
    LFSTableName_(tableName_),
    LFSTime_
    (
        Time::controlDictName,
        masterDir_,
        LFSTableName_
    ),

    settingsFile_(LFSlibraryPath_/"tableProperties"),
    settingsDict_(settingsFile_),

    eqvInterval_(settingsDict_.lookup("eqvrValues")),
    tInterval_(settingsDict_.lookup("tValues")),
    pInterval_(settingsDict_.lookup("pValues")),
    egrInterval_(settingsDict_.lookup("egrValues")),

    pMinForLibrary_(min(pInterval_)),
    pMaxForLibrary_(max(pInterval_)),

    tMinForLibrary_(min(tInterval_)),
    tMaxForLibrary_(max(tInterval_)),

    eqvMinForLibrary_(min(eqvInterval_)),
    eqvMaxForLibrary_(max(eqvInterval_)),
    
    egrMinForLibrary_(min(egrInterval_)),
    egrMaxForLibrary_(max(egrInterval_)),

    nEqvIntervals_(eqvInterval_.size()),
    nTIntervals_(tInterval_.size()),
    nPIntervals_(pInterval_.size()),
    nEGRIntervals_(egrInterval_.size()),

    eqvMin_(min(eqvInterval_)),
    eqvMax_(max(eqvInterval_)),

    TMin_(min(tInterval_)),
    TMax_(max(tInterval_)),

    pMin_(min(pInterval_)),
    pMax_(max(pInterval_)),
    
    EGRMin_(min(egrInterval_)),
    EGRMax_(max(egrInterval_)),

    LFSData_
    (
        IOobject
        (
            "laminarFlameSpeedTable",
            LFSTime_.constant(),
            LFSTime_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )

    ),

    deltaLData_
    (
        IOobject
        (
            "deltaLTable",
            LFSTime_.constant(),
            LFSTime_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )

    ),

    dataIntervals_(4),

    uniformEqvr_(false),
    uniformEqvrValue_(1.0)

{

    if(coeffsDict_.found("uniformEqvr"))
    {
        uniformEqvr_ = Switch(coeffsDict_.lookup("uniformEqvr"));
        uniformEqvrValue_ = readScalar(coeffsDict_.lookup("uniformEqvrValue"));
    }

    dataIntervals_.set(0, eqvInterval_);
    dataIntervals_.set(1, tInterval_);
    dataIntervals_.set(2, pInterval_);
    dataIntervals_.set(3, egrInterval_);

}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

tabulatedEGRLFS::~tabulatedEGRLFS()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //



tmp<volScalarField> tabulatedEGRLFS::Su0pTphi
(
    const volScalarField& p,
    const volScalarField& Tu,
    scalar phi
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
        Su0[celli] = Su0pTphi(p[celli], Tu[celli], phi, 0.0);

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
                    phi,
                    0.0
                );
        }
    }

    return tSu0;
}


tmp<volScalarField> tabulatedEGRLFS::operator()() const
{
    //- The laminar flame speed is calculated only using the actual equivalence ratio (Eqvr),
    //  because if we have EGR with O2 the Phi (equivalence ratio user-specified) changes.

    const volScalarField& phi =
        const_cast<volScalarField&>
        (p_.mesh().lookupObject<volScalarField>("Eqvr"));

    const volScalarField& egr =
        const_cast<volScalarField&>
        (p_.mesh().lookupObject<volScalarField>("actualEGR"));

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

    {
        return Su0pTphi
        (
            p_,
            Tu(),
            phi,
            egr
        );
    }
}



tmp<volScalarField> tabulatedEGRLFS::deltaL() const
{

    const volScalarField& phi =
        const_cast<volScalarField&>
        (p_.mesh().lookupObject<volScalarField>("Eqvr"));

    const volScalarField& egr =
        const_cast<volScalarField&>
        (p_.mesh().lookupObject<volScalarField>("actualEGR"));

/*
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
*/

    {
        return deltaLpTphi
        (
            p_,
            Tu(),
            phi,
            egr
        );
    }
}


tmp<volScalarField> tabulatedEGRLFS::alphaStoich() const
{

    tmp<volScalarField> tAlphaStoich
    (
        new volScalarField
        (
            IOobject
            (
                "alphaStoich",
                p_.time().timeName(),
                p_.db(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            p_.mesh(),
            dimensionedScalar("alphaStoich", dimless, 0.0)
        )
    );


    return tAlphaStoich;
}



// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
