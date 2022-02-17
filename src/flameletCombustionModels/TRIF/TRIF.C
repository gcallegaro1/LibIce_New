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
#include "fixedValueFvPatchFields.H"
#include "pdfFunctions.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace regionModels
{
namespace flameletCombustionModels
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(TRIF, 0);
addToRunTimeSelectionTable(flameletCombustionModel, TRIF, mesh);
addToRunTimeSelectionTable(flameletCombustionModel, TRIF, dictionary);

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

const scalar TRIF::maxAlpha_ = 10000;
const scalar TRIF::maxBeta_ = 10000;
const scalar TRIF::minSegZ_ = 1e-2;

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

TRIF::TRIF
(
    const word& modelType,
    const fvMesh& mesh,
    const scalar& pAv,
    const scalar& dpdtAv,
    const label& flameletIndex,
    const autoPtr<scalarDissipationRate>& sdr,
    const autoPtr<flameletCombustionLibrary>& fcl
):
    flameletCombustionModel(modelType, mesh, pAv, dpdtAv, flameletIndex, sdr, fcl),

    pThermo_(psiReactionThermo::New(regionMesh())),

    thermo_(pThermo_()),

   /* chemistry_
    (
        IOobject
        (
            "chemistryProperties",
            mesh.time().constant(),
            mesh,
            IOobject::MUST_READ_IF_MODIFIED,
            IOobject::NO_WRITE
        )
    ),*/

    chemistry_
    (
        IOobject
        (
            "chemistryProperties",
            regionMesh().time().constant(),
            regionMesh(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),
    
    composition_(thermo_.composition()),
    Y_(composition_.Y()),
    Ytracers_(Y_.size()),
    Youtput_(fcl->outputSpecies().size()),

    T_(thermo_.T()),

    Tu_
    (
        IOobject
        (
            "Tu",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh()
    ),

    p_(thermo_.p()),
    rho_(thermo_.rho()),

    rhou_
    (
        IOobject
        (
            "rhou",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimDensity, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    h_
    (
        IOobject
        (
            "enthalpy",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimEnergy/dimMass, 0.0),
        hBoundaryTypes()
    ),

    hu_
    (
        IOobject
        (
            "hu",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimEnergy/dimMass, 0.0),
        huBoundaryTypes()
    ),

    normalizedC_
    (
        IOobject
        (
            "normalizedC",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    c_
    (
        IOobject
        (
            "c",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    cPSR_
    (
        IOobject
        (
            "cPSR",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        c_
    ),

    c0_
    (
        IOobject
        (
            "c0",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    cMax_
    (
        IOobject
        (
            "cMax",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    YI_
    (
        IOobject
        (
            "YI",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    Chi_
    (
        IOobject
        (
            "Chi" + Foam::name(flameletIndex),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar
        (
            "zero",
            dimensionSet(0, 0, -1, 0, 0, 0, 0),
            0.0
        ),
        fixedValueFvPatchScalarField::typeName
    ),

    Ydefault_
    (
        IOobject
        (
            "Ydefault",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh()
    ),

    RR_(Y_.size()),

    Sh_
    (
        IOobject
        (
            "Sh" + Foam::name(flameletIndex),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        regionMesh(),
        dimensionedScalar("zero", dimEnergy/dimTime/dimVolume, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    RRNO_
    (
        IOobject
        (
            "RRNO" + Foam::name(flameletIndex),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE//,
            //false
        ),
        regionMesh(),
        dimensionedScalar("zero", dimMass/dimVolume/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    RRNO2_
    (
        IOobject
        (
            "RRNO2" + Foam::name(flameletIndex),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE//,
            //false
        ),
        regionMesh(),
        dimensionedScalar("zero", dimMass/dimVolume/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    RRN2O_
    (
        IOobject
        (
            "RRN2O" + Foam::name(flameletIndex),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE//,
            //false
        ),
        regionMesh(),
        dimensionedScalar("zero", dimMass/dimVolume/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    U_
    (
        IOobject
        (
            "flameletU" + Foam::name(flameletIndex),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedVector
        (
            "zero", dimVelocity, vector::zero
        )
    ),
    gasProperties_(Y_.size()),

    flameletRR_(Y_.size()),

    flameletSh_
    (
        IOobject
        (
            "flameletSh" + Foam::name(flameletIndex),
            primaryMesh().time().timeName(),
            primaryMesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        primaryMesh(),
        dimensionedScalar("zero", dimEnergy/dimTime/dimVolume, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    NOxLib_
    (
        NOxLibrary::New
        (
            fcl_->chemistryTableProperties(),
            regionMesh().time(),
            fcl_
        )
    ),

    NOx_
    (
        IOobject
        (
            "NOx" + Foam::name(flameletIndex),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    maxNOx_
    (
        IOobject
        (
            "maxNOx" + Foam::name(flameletIndex),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    fuelInletName_(chemistry_.lookup("fuelInletPatchName")),
    airInletName_(chemistry_.lookup("airInletPatchName")),
    fuelInletIndex_(-1),
    airInletIndex_(-1),
    nSubCycles_(readLabel(chemistry_.lookup("nSubCycles"))),
    nMixingSubSteps_(readLabel(chemistry_.lookup("nMixingSubSteps"))),
    inertSpecie_(thermo_.lookup("inertSpecie")),
    chiEff_(readScalar(chemistry_.lookup("chiEff"))),
    ChiIg_(readScalar(chemistry_.lookup("chiIgnition"))),
    clone_(false),
    speciesToIntegrate_(0),
    integrateSpecies_(Y_.size(), false),
    Y0air_(Y_.size(), 0.0),
    Y0fuel_(Y_.size(), 0.0),

    YOutputAir_(Youtput_.size(), 0.0),
    YOutputFuel_(Youtput_.size(), 0.0),

    RIFSoot_
    (
        flameletSootModel::New
        (
            thermo_,
            rho_,
            Chi_
        )
    ),
    minPdfErr_(1e-50),
    minMassFractionForIntegration_(SMALL),
    minPdfPoints_(15),
    useParallelSolver_(false),
    approximatePDF_(false),
    solveUpToMaxZ_(false),

    zMaxForRR_(GREAT),

    zForLibrary_
    (
        IOobject
        (
            "zForLibrary" + Foam::name(flameletIndex),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    chiForLibrary_
    (
        IOobject
        (
            "chiForLibrary" + Foam::name(flameletIndex),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    z2ForLibrary_
    (
        IOobject
        (
            "z2ForLibrary" + Foam::name(flameletIndex),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    c2ForLibrary_
    (
        IOobject
        (
            "c2ForLibrary" + Foam::name(flameletIndex),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    shSourceForLibrary_
    (
        IOobject
        (
            "shSourceForLibrary" + Foam::name(flameletIndex),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    pvSource_
    (
        IOobject
        (
            "pvSource" + Foam::name(flameletIndex),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),


    spInfo_(Y_.size()),

    virtualFuelZ_
    (
        IOobject
        (
            "virtualFuelZ" + Foam::name(flameletIndex_),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    virtualO2Z_
    (
        IOobject
        (
            "virtualO2Z" + Foam::name(flameletIndex_),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    virtualCO2Z_
    (
        IOobject
        (
            "virtualCO2Z" + Foam::name(flameletIndex_),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    virtualCOZ_
    (
        IOobject
        (
            "virtualCOZ" + Foam::name(flameletIndex_),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    virtualH2OZ_
    (
        IOobject
        (
            "virtualH2OZ" + Foam::name(flameletIndex_),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    virtualN2Z_
    (
        IOobject
        (
            "virtualN2Z" + Foam::name(flameletIndex_),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    virtualH2Z_
    (
        IOobject
        (
            "virtualH2Z" + Foam::name(flameletIndex_),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    computedVirtualSpeciesDistribution_(false),
    includeFuelEvaporationOnRR_(chemistry_.lookupOrDefault("includeFuelEvaporationOnRR", false)),
    TMinForRR_(300.0),
    fuelHl_(chemistry_.lookupOrDefault("fuelHl", 0.0)),
    verbose_(chemistry_.lookupOrDefault("verbose", true)),
    useApproximatedPow_(chemistry_.lookupOrDefault("useApproximatedPow", false)),
    deltaPDF_(chemistry_.lookupOrDefault("deltaPDF", false)),
    limitPvSourceWithDelay_(chemistry_.lookupOrDefault("limitPvSourceWithDelay", false)),
    convergedCOut_(regionMesh().time().path()/"convergedC.out"),
    constantPressure_(chemistry_.lookupOrDefault("constantPressure", false)),
    computeNOx_(chemistry_.lookupOrDefault("computeNOx", true)),

    residualsForConvergence_(chemistry_.lookupOrDefault("residualsForConvergence", 0.0)),
    convergedFlamelet_(false),
    errMaxBetaPDF_(chemistry_.lookupOrDefault("errMaxBetaPDF", 2.0)),

    integrateSootInBetaPDF_(chemistry_.lookupOrDefault("integrateSootInBetaPDF", false)),
    writeBetaPDFStats_(chemistry_.lookupOrDefault("writeBetaPDFStats", false)),
    useInterpolationForBetaPDFIntegration_(chemistry_.lookupOrDefault("useInterpolationForBetaPDFIntegration", false)),
    correctMeshError_(chemistry_.lookupOrDefault("correctMeshError", true)),

    nInterpolationLevels_(10),
    epsilonPdfInterp_(pow(1.0, -nInterpolationLevels_)),

    NPdfInterp_(20),
    MPdfInterp_(50),
    maxMeshError_(1e-3),
    zArrayInterp_(0),

    segZ2Min_(1e-4),
    segZ2Max_(1.0),
    maxAlphaBetaValue_(1000.0),
    coarseFuelInterpolation_(true),
    coeffZStoichForVirtualSpecies_(4.0),
    StrangSplit_(false),
    fullyImplicit_(false),

    zMaxForIgnition_(fcl_->ZMaxForLibrary()),   
    unlockIgnition_(false),
    maxCUnlock_(1.0) 

{

    Info    << nl << "Multiple representative interactive flamelet combustion model with tabulated kinetics."
            << nl
            << "Implementation dedicated to Prof. Norbert Peters (1942-2015)" << nl << endl;

    Info << "\nCreating flamelet " << flameletIndex << endl;

    Info << "Check" << endl;

    initializeTracers();
    checkBoundaries();
    Info << "setRR" << endl;
    setRR();
    Info << "setGas" << endl;
    setGasProperties();
    Info << "updateP" << endl;
    updateP();
    Info << "checkSpecies" << endl;
    checkSpecies();
    Info << "checked" << endl;

    if(chemistry_.found("cloneFlamelet"))
    {
        clone_ = Switch(chemistry_.lookup("cloneFlamelet"));
    }

    if
    (chemistry_.found("minPdfErr"))
    {
        minPdfErr_ = readScalar(chemistry_.lookup("minPdfErr"));
    }

    if
    (chemistry_.found("minMassFractionForIntegration"))
    {
        minMassFractionForIntegration_ = readScalar(chemistry_.lookup("minMassFractionForIntegration"));
    }

    if
    (chemistry_.found("minPdfPoints"))
    {
        minPdfPoints_ = readLabel(chemistry_.lookup("minPdfPoints"));
    }

    if
    (chemistry_.found("useParallelSolver"))
    {
        useParallelSolver_ = Switch(chemistry_.lookup("useParallelSolver"));
    }

    if
    (chemistry_.found("approximatePDF"))
    {
        approximatePDF_ = Switch(chemistry_.lookup("approximatePDF"));
        minPdfErr_ = readScalar(chemistry_.lookup("minPdfErr"));
        minPdfPoints_ = readLabel(chemistry_.lookup("minPdfPoints"));
    }

    if
    (chemistry_.found("solveUpToMaxZ"))
    {
        solveUpToMaxZ_ = Switch(chemistry_.lookup("solveUpToMaxZ"));
    }

    if
    (chemistry_.found("zMaxForRR"))
    {
        zMaxForRR_ = readScalar(chemistry_.lookup("zMaxForRR"));
    }

    if
    (chemistry_.found("Scc"))
    {
        Scc_ = readScalar(chemistry_.lookup("Scc"));
    }
    else
    {
        Scc_ = 1.0;
    }

    if(chemistry_.found("coarseFuelInterpolation"))
    {
        coarseFuelInterpolation_ = Switch(chemistry_.lookup("coarseFuelInterpolation"));
    }


    if
    (chemistry_.found("segZ2Min"))
    {
        segZ2Min_ = readScalar(chemistry_.lookup("segZ2Min"));
    }
    if
    (chemistry_.found("segZ2Max"))
    {
        segZ2Max_ = readScalar(chemistry_.lookup("segZ2Max"));
    }
    if
    (chemistry_.found("maxAlphaBetaValue"))
    {
        maxAlphaBetaValue_ = readScalar(chemistry_.lookup("maxAlphaBetaValue"));
    }

    if
    (chemistry_.found("nInterpolationLevels"))
    {
        nInterpolationLevels_ = readLabel(chemistry_.lookup("nInterpolationLevels"));
        epsilonPdfInterp_ = pow(10.0, -nInterpolationLevels_);

        Info << "eps = " << epsilonPdfInterp_ << ", at " << nInterpolationLevels_ << " levels" << endl;

    }


    if
    (chemistry_.found("NPdfInterp"))
    {
        NPdfInterp_ = readLabel(chemistry_.lookup("NPdfInterp"));
    }

    if
    (chemistry_.found("MPdfInterp"))
    {
        MPdfInterp_ = readLabel(chemistry_.lookup("MPdfInterp"));
    }

    if
    (chemistry_.found("StrangSplit"))
    {
        StrangSplit_ = Switch(chemistry_.lookup("StrangSplit"));
    }

    if
    (chemistry_.found("fullyImplicit"))
    {
        fullyImplicit_ = Switch(chemistry_.lookup("fullyImplicit"));
    }

    setParallelVectors();
    setInterpolationVectors();

    initializeHHu();
    computeRhou();

    if(chemistry_.found("equivMaxForIgnition"))
    {
        equivMaxForIgnition_ = readScalar(chemistry_.lookup("equivMaxForIgnition"));  
        zMaxForIgnition_ = equivMaxForIgnition_/(equivMaxForIgnition_ - 1.0 + 1.0/fcl_->stoichiometricMixtureFraction());
        maxCUnlock_ = readScalar(chemistry_.lookup("maxCUnlock"));  
        Info << "up to ignition, reaction rate will be limited for Z > " << zMaxForIgnition_ << endl;

    }
    Info << "end constructor TRIF" << endl;

}

TRIF::TRIF
(
    const word& modelType,
    const fvMesh& mesh,
    const scalar& pAv,
    const scalar& dpdtAv,
    const label& flameletIndex,
    const autoPtr<scalarDissipationRate>& sdr,
    const autoPtr<flameletCombustionLibrary>& fcl,
    const dictionary& dict
):
    flameletCombustionModel(modelType, mesh, pAv, dpdtAv, flameletIndex, sdr, fcl, dict),

    pThermo_(psiReactionThermo::New(regionMesh())),

    thermo_(pThermo_()),

    chemistry_
    (
        IOobject
        (
            "chemistryProperties",
            regionMesh().time().constant(),
            regionMesh(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),

    composition_(thermo_.composition()),
    Y_(composition_.Y()),
    Ytracers_(Y_.size()),
    Youtput_(fcl->outputSpecies().size()),

    T_(thermo_.T()),

    Tu_
    (
        IOobject
        (
            "Tu",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh()
    ),

    p_(thermo_.p()),
    rho_(thermo_.rho()),

    rhou_
    (
        IOobject
        (
            "rhou",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimDensity, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    h_
    (
        IOobject
        (
            "enthalpy",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimEnergy/dimMass, 0.0),
        hBoundaryTypes()
    ),

    hu_
    (
        IOobject
        (
            "hu",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimEnergy/dimMass, 0.0),
        huBoundaryTypes()
    ),

    normalizedC_
    (
        IOobject
        (
            "normalizedC",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    c_
    (
        IOobject
        (
            "c",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    cPSR_
    (
        IOobject
        (
            "cPSR",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        c_
    ),


    c0_
    (
        IOobject
        (
            "c0",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    cMax_
    (
        IOobject
        (
            "cMax",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    YI_
    (
        IOobject
        (
            "YI",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    Chi_
    (
        IOobject
        (
            "Chi" + Foam::name(flameletIndex),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar
        (
            "zero",
            dimensionSet(0, 0, -1, 0, 0, 0, 0),
            0.0
        ),
        fixedValueFvPatchScalarField::typeName
    ),

    Ydefault_
    (
        IOobject
        (
            "Ydefault",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh()
    ),

    RR_(Y_.size()),

    Sh_
    (
        IOobject
        (
            "Sh" + Foam::name(flameletIndex),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimEnergy/dimTime/dimVolume, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    RRNO_
    (
        IOobject
        (
            "RRNO" + Foam::name(flameletIndex),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE//,
            //false
        ),
        regionMesh(),
        dimensionedScalar("zero", dimMass/dimVolume/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    RRNO2_
    (
        IOobject
        (
            "RRNO2" + Foam::name(flameletIndex),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE//,
            //false
        ),
        regionMesh(),
        dimensionedScalar("zero", dimMass/dimVolume/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    RRN2O_
    (
        IOobject
        (
            "RRN2O" + Foam::name(flameletIndex),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE//,
            //false
        ),
        regionMesh(),
        dimensionedScalar("zero", dimMass/dimVolume/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    U_
    (
        IOobject
        (
            "flameletU" + Foam::name(flameletIndex),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedVector
        (
            "zero", dimVelocity, vector::zero
        )
    ),
    gasProperties_(Y_.size()),

    flameletRR_(Y_.size()),

    flameletSh_
    (
        IOobject
        (
            "flameletSh" + Foam::name(flameletIndex),
            primaryMesh().time().timeName(),
            primaryMesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        primaryMesh(),
        dimensionedScalar("zero", dimEnergy/dimTime/dimVolume, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    NOxLib_
    (
        NOxLibrary::New
        (
            fcl_->chemistryTableProperties(),
            regionMesh().time(),
            fcl_
        )
    ),

    NOx_
    (
        IOobject
        (
            "NOx" + Foam::name(flameletIndex),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    maxNOx_
    (
        IOobject
        (
            "maxNOx" + Foam::name(flameletIndex),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    airInletName_(chemistry_.lookup("airInletPatchName")),
    fuelInletIndex_(-1),
    airInletIndex_(-1),
    nSubCycles_(readLabel(chemistry_.lookup("nSubCycles"))),
    nMixingSubSteps_(readLabel(chemistry_.lookup("nMixingSubSteps"))),
    inertSpecie_(thermo_.lookup("inertSpecie")),
    chiEff_(readScalar(chemistry_.lookup("chiEff"))),
    ChiIg_(readScalar(chemistry_.lookup("chiIgnition"))),
    clone_(false),
    speciesToIntegrate_(0),
    integrateSpecies_(Y_.size(), false),
    Y0air_(Y_.size(), 0.0),
    Y0fuel_(Y_.size(), 0.0),

    YOutputAir_(Youtput_.size(), 0.0),
    YOutputFuel_(Youtput_.size(), 0.0),

    RIFSoot_
    (
        flameletSootModel::New
        (
            thermo_,
            rho_,
            Chi_
        )
    ),
    minPdfErr_(1e-50),
    minMassFractionForIntegration_(SMALL),
    minPdfPoints_(15),
    useParallelSolver_(false),
    approximatePDF_(false),
    solveUpToMaxZ_(false),
    zMaxForRR_(GREAT),

    zForLibrary_
    (
        IOobject
        (
            "zForLibrary",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    ),

    chiForLibrary_
    (
        IOobject
        (
            "chiForLibrary",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    z2ForLibrary_
    (
        IOobject
        (
            "z2ForLibrary",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    c2ForLibrary_
    (
        IOobject
        (
            "c2ForLibrary",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    shSourceForLibrary_
    (
        IOobject
        (
            "c2ForLibrary",
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    pvSource_
    (
        IOobject
        (
            "pvSource" + Foam::name(flameletIndex),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    spInfo_(Y_.size()),

    virtualFuelZ_
    (
        IOobject
        (
            "virtualFuelZ" + Foam::name(flameletIndex_),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    virtualO2Z_
    (
        IOobject
        (
            "virtualO2Z" + Foam::name(flameletIndex_),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    virtualCO2Z_
    (
        IOobject
        (
            "virtualCO2Z" + Foam::name(flameletIndex_),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    virtualCOZ_
    (
        IOobject
        (
            "virtualCOZ" + Foam::name(flameletIndex_),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    virtualH2OZ_
    (
        IOobject
        (
            "virtualH2OZ" + Foam::name(flameletIndex_),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    virtualN2Z_
    (
        IOobject
        (
            "virtualN2Z" + Foam::name(flameletIndex_),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    virtualH2Z_
    (
        IOobject
        (
            "virtualH2Z" + Foam::name(flameletIndex_),
            regionMesh().time().timeName(),
            regionMesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        regionMesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName

    ),

    computedVirtualSpeciesDistribution_(false),
    includeFuelEvaporationOnRR_(chemistry_.lookupOrDefault("includeFuelEvaporationOnRR", false)),
    TMinForRR_(300.0),
    fuelHl_(chemistry_.lookupOrDefault("fuelHl", 0.0)),
    verbose_(chemistry_.lookupOrDefault("verbose", true)),
    useApproximatedPow_(chemistry_.lookupOrDefault("useApproximatedPow", false)),
    deltaPDF_(chemistry_.lookupOrDefault("deltaPDF", false)),
    limitPvSourceWithDelay_(chemistry_.lookupOrDefault("limitPvSourceWithDelay", false)),
    convergedCOut_(regionMesh().time().path()/"convergedC.out"),
    constantPressure_(chemistry_.lookupOrDefault("constantPressure", false)),
    computeNOx_(chemistry_.lookupOrDefault("computeNOx", true)),

    residualsForConvergence_(chemistry_.lookupOrDefault("residualsForConvergence", 0.0)),
    convergedFlamelet_(false),
    errMaxBetaPDF_(chemistry_.lookupOrDefault("errMaxBetaPDF", 2.0)),

    integrateSootInBetaPDF_(chemistry_.lookupOrDefault("integrateSootInBetaPDF", false)),
    writeBetaPDFStats_(chemistry_.lookupOrDefault("writeBetaPDFStats", false)),
    useInterpolationForBetaPDFIntegration_(chemistry_.lookupOrDefault("useInterpolationForBetaPDFIntegration", false)),
    correctMeshError_(chemistry_.lookupOrDefault("correctMeshError", true)),

    nInterpolationLevels_(10),
    epsilonPdfInterp_(pow(1.0, -nInterpolationLevels_)),

    NPdfInterp_(20),
    MPdfInterp_(50),
    maxMeshError_(1e-3),
    zArrayInterp_(0),

    segZ2Min_(1e-4),
    segZ2Max_(1.0),
    maxAlphaBetaValue_(1000.0),
    coarseFuelInterpolation_(true),
    coeffZStoichForVirtualSpecies_(4.0),
    StrangSplit_(false),
    fullyImplicit_(false),
    
    zMaxForIgnition_(fcl_->ZMaxForLibrary()),
    unlockIgnition_(false),
    maxCUnlock_(1.0)     
{

    Info    << nl << "Multiple representative interactive flamelet combustion model with tabulated kinetics."
            << nl
            << "Implementation dedicated to Prof. Norbert Peters (1942-2015)" << nl << endl;

    Info << "\nCreating flamelet " << flameletIndex << endl;

    Info << "Check" << endl;

    initializeTracers();
    checkBoundaries();
    Info << "setRR" << endl;
    setRR();
    Info << "setGas" << endl;
    setGasProperties();
    Info << "updateP" << endl;
    updateP();
    Info << "checkSpecies" << endl;
    checkSpecies();
    Info << "checked" << endl;

    initializeHHu();
    computeRhou();

    if(chemistry_.found("cloneFlamelet"))
    {
        clone_ = Switch(chemistry_.lookup("cloneFlamelet"));
    }

    if
    (chemistry_.found("minPdfErr"))
    {
        minPdfErr_ = readScalar(chemistry_.lookup("minPdfErr"));
    }

    if
    (chemistry_.found("minMassFractionForIntegration"))
    {
        minMassFractionForIntegration_ = readScalar(chemistry_.lookup("minMassFractionForIntegration"));
    }

    if
    (chemistry_.found("minPdfPoints"))
    {
        minPdfPoints_ = readLabel(chemistry_.lookup("minPdfPoints"));
    }

    if
    (chemistry_.found("useParallelSolver"))
    {
        useParallelSolver_ = Switch(chemistry_.lookup("useParallelSolver"));
    }

    if
    (chemistry_.found("approximatePDF"))
    {
        approximatePDF_ = Switch(chemistry_.lookup("approximatePDF"));
        minPdfErr_ = readScalar(chemistry_.lookup("minPdfErr"));
        minPdfPoints_ = readLabel(chemistry_.lookup("minPdfPoints"));
    }

    if
    (chemistry_.found("solveUpToMaxZ"))
    {
        solveUpToMaxZ_ = Switch(chemistry_.lookup("solveUpToMaxZ"));
    }

    if
    (chemistry_.found("zMaxForRR"))
    {
        zMaxForRR_ = readScalar(chemistry_.lookup("zMaxForRR"));
    }

    if
    (chemistry_.found("Scc"))
    {
        Scc_ = readScalar(chemistry_.lookup("Scc"));
    }
    else
    {
        Scc_ = 1.0;
    }

    if(chemistry_.found("coarseFuelInterpolation"))
    {
        coarseFuelInterpolation_ = Switch(chemistry_.lookup("coarseFuelInterpolation"));
    }


    if
    (chemistry_.found("segZ2Min"))
    {
        segZ2Min_ = readScalar(chemistry_.lookup("segZ2Min"));
    }
    if
    (chemistry_.found("segZ2Max"))
    {
        segZ2Max_ = readScalar(chemistry_.lookup("segZ2Max"));
    }
    if
    (chemistry_.found("maxAlphaBetaValue"))
    {
        maxAlphaBetaValue_ = readScalar(chemistry_.lookup("maxAlphaBetaValue"));
    }

    if
    (chemistry_.found("nInterpolationLevels"))
    {
        nInterpolationLevels_ = readLabel(chemistry_.lookup("nInterpolationLevels"));
        epsilonPdfInterp_ = pow(10.0, -nInterpolationLevels_);

        Info << "eps = " << epsilonPdfInterp_ << ", at " << nInterpolationLevels_ << " levels" << endl;

    }


    if
    (chemistry_.found("NPdfInterp"))
    {
        NPdfInterp_ = readLabel(chemistry_.lookup("NPdfInterp"));
    }

    if
    (chemistry_.found("MPdfInterp"))
    {
        MPdfInterp_ = readLabel(chemistry_.lookup("MPdfInterp"));
    }

    if
    (chemistry_.found("StrangSplit"))
    {
        StrangSplit_ = Switch(chemistry_.lookup("StrangSplit"));
    }


    if
    (chemistry_.found("fullyImplicit"))
    {
        fullyImplicit_ = Switch(chemistry_.lookup("fullyImplicit"));
    }

    setParallelVectors();
    setInterpolationVectors();


    initializeHHu();
    computeRhou();
    
    if(chemistry_.found("equivMaxForIgnition"))
    {
        equivMaxForIgnition_ = readScalar(chemistry_.lookup("equivMaxForIgnition"));  
        zMaxForIgnition_ = equivMaxForIgnition_/(equivMaxForIgnition_ - 1.0 + 1.0/fcl_->stoichiometricMixtureFraction());
        maxCUnlock_ = readScalar(chemistry_.lookup("maxCUnlock"));          
        Info << "up to ignition, reaction rate will be limited for Z > " << zMaxForIgnition_ << endl;
        
    }    

    Info << "end constructor TRIF" << endl;

}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

TRIF::~TRIF()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //


void TRIF::updateP()
{
    p_ = dimensionedScalar("press", dimPressure, pAv());
}


const PtrList<volScalarField>& TRIF::Y() const
{
    return Y_;
}

PtrList<volScalarField>& TRIF::Y()
{
    return Y_;
}

bool TRIF::isActive(const volScalarField& Z) const
{

    if(max(Z).value() > 1e-10)
    {
        return true;
    }
    else
    {
        return false;
    }
}

void TRIF::cloneFlamelet(const autoPtr<flameletCombustionModel>& Fm)
{

    // clone species distribution
    forAll(Y_, i)
    {
        const volScalarField& Yclone = Fm().thermo().composition().Y()[i];
        forAll(Y_[i], celli)
        {
            Y_[i][celli] = Yclone[celli];
        }
        Y_[i].correctBoundaryConditions();
    }

    const volScalarField&  virtualFuelZClone = Fm().virtualFuelZ();
    const volScalarField&  virtualO2ZClone = Fm().virtualO2Z();
    const volScalarField&  virtualCO2ZClone = Fm().virtualCO2Z();
    const volScalarField&  virtualCOZClone = Fm().virtualCOZ();
    const volScalarField&  virtualH2OZClone = Fm().virtualH2OZ();
    const volScalarField&  virtualN2ZClone = Fm().virtualN2Z();
    const volScalarField&  virtualH2ZClone = Fm().virtualH2Z();

    forAll(virtualFuelZClone, celli)
    {
        virtualFuelZ_[celli] = virtualFuelZClone[celli];
        virtualO2Z_[celli] = virtualO2ZClone[celli];
        virtualCO2Z_[celli] = virtualCO2ZClone[celli];
        virtualCOZ_[celli] = virtualCOZClone[celli];
        virtualH2OZ_[celli] = virtualH2OZClone[celli];
        virtualN2Z_[celli] = virtualN2ZClone[celli];
        virtualH2Z_[celli] = virtualH2ZClone[celli];
    }

    virtualFuelZ_.correctBoundaryConditions();
    virtualO2Z_.correctBoundaryConditions();
    virtualCO2Z_.correctBoundaryConditions();
    virtualCOZ_.correctBoundaryConditions();
    virtualH2OZ_.correctBoundaryConditions();
    virtualN2Z_.correctBoundaryConditions();
    virtualH2Z_.correctBoundaryConditions();

    const volScalarField& hsclone = Fm().thermo().he();
    volScalarField& hs = thermo().he();
    forAll(hs, celli)
    {
        hs[celli] = hsclone[celli];
    }

    volScalarField::Boundary& bhs = hs.boundaryFieldRef();

    forAll(bhs, patchi)
    {
        forAll(bhs[patchi], facei)
        {
            bhs[patchi][facei] = hsclone.boundaryField()[patchi][facei] ;
        }
    }

    volScalarField& Tsource = const_cast<volScalarField&>
    (
        Fm().regionMesh().lookupObject<volScalarField>("T")
    );

    volScalarField& Ttarget = const_cast<volScalarField&>
    (
        regionMesh().lookupObject<volScalarField>("T")
    );

    volScalarField::Boundary& bTarget = Ttarget.boundaryFieldRef();

    forAll(Ttarget.boundaryField(), patchi)
    {
        forAll(Ttarget.boundaryField()[patchi], facei)
        {
            bTarget[patchi][facei] = Tsource.boundaryField()[patchi][facei] ;
        }
    }

    volScalarField& cSource = const_cast<volScalarField&>
    (
        Fm().regionMesh().lookupObject<volScalarField>("c")
    );

    volScalarField& c0Source = const_cast<volScalarField&>
    (
        Fm().regionMesh().lookupObject<volScalarField>("c0")
    );

    volScalarField& cMaxSource = const_cast<volScalarField&>
    (
        Fm().regionMesh().lookupObject<volScalarField>("cMax")
    );

    volScalarField& normalizedCSource = const_cast<volScalarField&>
    (
        Fm().regionMesh().lookupObject<volScalarField>("normalizedC")
    );

 /*   forAll(c_, celli)
    {
        c_[celli] = cSource[celli];
        c0_[celli] = c0Source[celli];
        cMax_[celli] = cMaxSource[celli];
        normalizedC_[celli] = normalizedCSource[celli];
    }

    volScalarField::Boundary& bc = c_.boundaryFieldRef();
    volScalarField::Boundary& bc0 = c0_.boundaryFieldRef();
    volScalarField::Boundary& bcMax = cMax_.boundaryFieldRef();
    volScalarField::Boundary& bnormalizedC = normalizedC_.boundaryFieldRef();

    forAll(c_.boundaryField(), patchi)
    {
        forAll(c_.boundaryField()[patchi], facei)
        {
            bc[patchi][facei] = cSource.boundaryField()[patchi][facei] ;
            bc0[patchi][facei] = c0Source.boundaryField()[patchi][facei] ;
            bcMax[patchi][facei] = cMaxSource.boundaryField()[patchi][facei] ;
            bnormalizedC[patchi][facei] = normalizedCSource.boundaryField()[patchi][facei] ;
        }
    }*/

    thermo_.correct();

}


wordList TRIF::flameletSpecies() const
{

    wordList flameletNames(Y_.size());
    forAll(Y_, kk)
    {
        flameletNames[kk] = Y_[kk].name();
    }
    return flameletNames;

}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace surfaceFilmModels
} // End namespace regionModels
} // End namespace Foam

// ************************************************************************* //

