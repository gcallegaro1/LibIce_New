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

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(tabulatedLFSDualFuel, 0);

addToRunTimeSelectionTable
(
    laminarFlameSpeed,
    tabulatedLFSDualFuel,
    dictionary
);

const label tabulatedLFSDualFuel::nDimensions_(4);
const label tabulatedLFSDualFuel::nDimensionsAS_(2);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

tabulatedLFSDualFuel::tabulatedLFSDualFuel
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
    
    settingsAlphaStoichFile_(LFSlibraryPath_/"tablePropertiesAlphaStoich"),
    settingsAlphaStoichDict_(settingsAlphaStoichFile_),

    zInterval_1(settingsDict_.lookup("zValues_1")),
    zInterval_2(settingsDict_.lookup("zValues_2")),
    tInterval_(settingsDict_.lookup("tValues")),
    pInterval_(settingsDict_.lookup("pValues")),

    pMinForLibrary_(min(pInterval_)),
    pMaxForLibrary_(max(pInterval_)),

    tMinForLibrary_(min(tInterval_)),
    tMaxForLibrary_(max(tInterval_)),

    zMinForLibrary_1(min(zInterval_1)),
    zMaxForLibrary_1(max(zInterval_1)),
    zMinForLibrary_2(min(zInterval_2)),
    zMaxForLibrary_2(max(zInterval_2)),
    
    nZIntervals_1(zInterval_1.size()),
    nZIntervals_2(zInterval_2.size()),
    nTIntervals_(tInterval_.size()),
    nPIntervals_(pInterval_.size()),

    ZMin_1(min(zInterval_1)),
    ZMax_1(max(zInterval_1)),
    ZMin_2(min(zInterval_2)),
    ZMax_2(max(zInterval_2)),

    TMin_(min(tInterval_)),
    TMax_(max(tInterval_)),

    pMin_(min(pInterval_)),
    pMax_(max(pInterval_)),
    
    zIntervalAS_1(settingsAlphaStoichDict_.lookup("zValues_1")),
    zIntervalAS_2(settingsAlphaStoichDict_.lookup("zValues_2")),
    
    nZIntervalsAS_1(zIntervalAS_1.size()),
    nZIntervalsAS_2(zIntervalAS_2.size()),
        
    ZMinAS_1(min(zIntervalAS_1)),
    ZMaxAS_1(max(zIntervalAS_1)),
    ZMinAS_2(min(zIntervalAS_2)),
    ZMaxAS_2(max(zIntervalAS_2)),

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
    
    alphaStoichData_
    (
        IOobject
        (
            "alphaStoichTable",
            LFSTime_.constant(),
            LFSTime_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )

    ),

    dataIntervalsAS_(2),

    uniformZ_1(false),
    uniformZValue_1(1.0),
    uniformZ_2(false),
    uniformZValue_2(1.0)

{

    if(coeffsDict_.found("uniformZ_1"))
    {
        uniformZ_1 = Switch(coeffsDict_.lookup("uniformZ_1"));
        uniformZValue_1 = readScalar(coeffsDict_.lookup("uniformZValue_1"));
    }
    
    if(coeffsDict_.found("uniformZ_2"))
    {
        uniformZ_2 = Switch(coeffsDict_.lookup("uniformZ_2"));
        uniformZValue_2 = readScalar(coeffsDict_.lookup("uniformZValue_2"));
    }

    dataIntervals_.set(0, zInterval_2);
    dataIntervals_.set(1, zInterval_1);
    dataIntervals_.set(2, tInterval_);
    dataIntervals_.set(3, pInterval_);
    
    dataIntervalsAS_.set(0, zIntervalAS_2);
    dataIntervalsAS_.set(1, zIntervalAS_1);
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

tabulatedLFSDualFuel::~tabulatedLFSDualFuel()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

//- Get laminar flame speed
tmp<volScalarField> tabulatedLFSDualFuel::operator()() const
{
    const volScalarField& actualZFuel1 = p_.mesh().lookupObject<volScalarField>("ZFuel1");
    const volScalarField& actualZFuel2 = p_.mesh().lookupObject<volScalarField>("ZFuel2");
    const volScalarField& ZFuel1 = p_.mesh().lookupObject<volScalarField>("ZFuelPure1");
    const volScalarField& ZFuel2 = p_.mesh().lookupObject<volScalarField>("ZFuelPure2");
    
    scalar maxActualZFuel1 = max(actualZFuel1).value();
    scalar minActualZFuel1 = min(actualZFuel1).value();
    reduce(maxActualZFuel1, maxOp<scalar>());
    reduce(minActualZFuel1, minOp<scalar>());
    Info << "max ZFuel1 = " << maxActualZFuel1 << ", min ZFuel1 = " << minActualZFuel1 << endl;
    
    scalar maxZFuel1 = max(ZFuel1).value();
    scalar minZFuel1 = min(ZFuel1).value();
    reduce(maxZFuel1, maxOp<scalar>());
    reduce(minZFuel1, minOp<scalar>());
    Info << "max ZFuelPure1 = " << maxZFuel1 << ", min ZFuelPure1 = " << minZFuel1 << endl;
    
    scalar maxActualZFuel2 = max(actualZFuel2).value();
    scalar minActualZFuel2 = min(actualZFuel2).value();
    reduce(maxActualZFuel2, maxOp<scalar>());
    reduce(minActualZFuel2, minOp<scalar>());
    Info << "max ZFuel2 = " << maxActualZFuel2 << ", min ZFuel2 = " << minActualZFuel2 << endl;
    
    scalar maxZFuel2 = max(ZFuel2).value();
    scalar minZFuel2 = min(ZFuel2).value();
    reduce(maxZFuel2, maxOp<scalar>());
    reduce(minZFuel2, minOp<scalar>());
    Info << "max ZFuelPure2 = " << maxZFuel2 << ", min ZFuelPure2 = " << minZFuel2 << endl;

    {
        return Su0pTphi
        (
            p_,
            Tu(),
            ZFuel1,
            ZFuel2
        );
    }
}


//- Get laminar flame thickness
tmp<volScalarField> tabulatedLFSDualFuel::deltaL() const
{
    const volScalarField& actualZFuel1 = p_.mesh().lookupObject<volScalarField>("ZFuel1");
    const volScalarField& actualZFuel2 = p_.mesh().lookupObject<volScalarField>("ZFuel2");
    const volScalarField& ZFuel1 = p_.mesh().lookupObject<volScalarField>("ZFuelPure1");
    const volScalarField& ZFuel2 = p_.mesh().lookupObject<volScalarField>("ZFuelPure2");

    {
        return deltaLpTphi
        (
            p_,
            Tu(),
            ZFuel1,
            ZFuel2
        );
    }
}


//- Get the global stoichiometric air-fuel ratio
tmp<volScalarField> tabulatedLFSDualFuel::alphaStoich() const
{
    const volScalarField& actualZFuel1 = p_.mesh().lookupObject<volScalarField>("ZFuel1");
    const volScalarField& actualZFuel2 = p_.mesh().lookupObject<volScalarField>("ZFuel2");
    const volScalarField& ZFuel1 = p_.mesh().lookupObject<volScalarField>("ZFuelPure1");
    const volScalarField& ZFuel2 = p_.mesh().lookupObject<volScalarField>("ZFuelPure2");

    {
        return alphaStoichZ1Z2
        (
            p_,
            ZFuel1,
            ZFuel2
        );
    }
}



// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
