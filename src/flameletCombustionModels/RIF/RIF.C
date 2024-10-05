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

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace regionModels
{
namespace flameletCombustionModels
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(RIF, 0);
addToRunTimeSelectionTable(flameletCombustionModel, RIF, mesh);
addToRunTimeSelectionTable(flameletCombustionModel, RIF, dictionary);

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

const scalar RIF::maxAlpha_ = 10000;
const scalar RIF::maxBeta_ = 10000;
const scalar RIF::minSegZ_ = 1e-2;

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //



RIF::RIF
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

    chemistryPtr_
    (
        BasicChemistryModel<psiReactionThermo>::New(thermo_)
    ),

    chemistry_(chemistryPtr_()),

    composition_(thermo_.composition()),
    Y_(composition_.Y()),
    T_(thermo_.T()),
    p_(thermo_.p()),
    rho_(thermo_.rho()),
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

    RRSpecies_(0),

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
    fuelHl_(chemistry_.lookupOrDefault<scalar>("fuelHl", 0.0)),
    verbose_(chemistry_.lookupOrDefault("verbose", true)),
    useApproximatedPow_(chemistry_.lookupOrDefault("useApproximatedPow", false)),
    debugEqns_(chemistry_.lookupOrDefault("debugEqns", true)),
    includeDpDt_(chemistry_.lookupOrDefault("includeDpDt", true)),
    deltaPDF_(chemistry_.lookupOrDefault("deltaPDF", false)),
    errMaxBetaPDF_(chemistry_.lookupOrDefault("errMaxBetaPDF", 2.0)),
    integrateSootInBetaPDF_(chemistry_.lookupOrDefault("integrateSootInBetaPDF", false)),
    writeBetaPDFStats_(chemistry_.lookupOrDefault("writeBetaPDFStats", false)),
    useInterpolationForBetaPDFIntegration_(chemistry_.lookupOrDefault("useInterpolationForBetaPDFIntegration", false)),
    correctMeshError_(chemistry_.lookupOrDefault("correctMeshError", true)),

    interpolationMethod_("graded"),
    nUniformIntervals_(1),
    nInterpolationLevels_(10),
    epsilonPdfInterp_(pow(10.0, -nInterpolationLevels_)),
    NPdfInterp_(20),
    MPdfInterp_(50),
    maxMeshError_(1e-3),
    zArrayInterp_(0),

    pdfIntegrationMethod_("trapezoid"),

    segZ2Min_(1e-4),
    segZ2Max_(1.0),
    maxAlphaBetaValue_(1000.0),
    coarseFuelInterpolation_(true),

    coeffZStoichForVirtualSpecies_(4.0),
    useCpCvRatioInVirtualSpecies_(false),

    hydrogenVirtualFuel_(false),
    limitMixingEnthalpy_(chemistry_.lookupOrDefault("limitMixingEnthalpy", true)),
    
    equationsInLog_(chemistry_.lookupOrDefault("limitMixingEnthalpy", false))



{

    Info    << nl << "Multiple representative interactive flamelet combustion model."
            << nl
            << "Implementation dedicated to Prof. Norbert Peters (1942-2015)" << nl << endl;

    Info << "\nCreating flamelet " << flameletIndex << endl;

    Info << "Check" << endl;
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

    if(chemistry_.found("coeffZStoichForVirtualSpecies"))
    {
        coeffZStoichForVirtualSpecies_ = readScalar(chemistry_.lookup("coeffZStoichForVirtualSpecies"));
    }
    if(chemistry_.found("useCpCvRatioInVirtualSpecies"))
    {
        useCpCvRatioInVirtualSpecies_ = Switch(chemistry_.lookup("useCpCvRatioInVirtualSpecies"));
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
    (chemistry_.found("maxMeshError"))
    {
        maxMeshError_ = readScalar(chemistry_.lookup("maxMeshError"));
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

    if(chemistry_.found("interpolationMethod"))
    {
        interpolationMethod_ = word(chemistry_.lookup("interpolationMethod"));
        if(interpolationMethod_ == "uniform")
        {
            nUniformIntervals_ = readLabel(chemistry_.lookup("nUniformIntervals"));
        }

        if(interpolationMethod_ == "uniform")
        {
            Info << "selecting " <<  interpolationMethod_ << " interpolation method" << endl;
        }
        else if(interpolationMethod_ == "graded")
        {
            Info << "selecting " <<  interpolationMethod_ << " interpolation method" << endl;
        }
        else
        {
            FatalErrorIn("unknown interpolation method ") << interpolationMethod_ << abort(FatalError) << endl;
        }
    }


    if(chemistry_.found("pdfIntegrationMethod"))
    {
        pdfIntegrationMethod_ = word(chemistry_.lookup("pdfIntegrationMethod"));

        if(pdfIntegrationMethod_ == "trapeziod")
        {
            Info << "selecting " <<  pdfIntegrationMethod_ << " interpolation method" << endl;
        }
        else if(pdfIntegrationMethod_ == "Simpson")
        {
            Info << "selecting " <<  pdfIntegrationMethod_ << " interpolation method" << endl;
        }
        else
        {
            FatalErrorIn("unknown integrationMethod method ") << pdfIntegrationMethod_ << abort(FatalError) << endl;
        }
    }
    setParallelVectors();
    setInterpolationVectors();

    Info << "Max T flamelet : " << max(T_).value() << endl;

    Info << "end constructor RIF" << endl;

}

RIF::RIF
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

    flameletCombustionModel(modelType, mesh, pAv, dpdtAv, flameletIndex, sdr, fcl),

    pThermo_(psiReactionThermo::New(regionMesh())),

    thermo_(pThermo_()),

    chemistryPtr_
    (
        BasicChemistryModel<psiReactionThermo>::New(thermo_)
    ),

    chemistry_(chemistryPtr_()),

    composition_(thermo_.composition()),
    Y_(composition_.Y()),
    T_(thermo_.T()),
    p_(thermo_.p()),
    rho_(thermo_.rho()),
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

    RRSpecies_(0),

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
    fuelHl_(chemistry_.lookupOrDefault<scalar>("fuelHl", 0.0)),
    verbose_(chemistry_.lookupOrDefault("verbose", true)),
    useApproximatedPow_(chemistry_.lookupOrDefault("useApproximatedPow", false)),
    debugEqns_(chemistry_.lookupOrDefault("debugEqns", true)),
    includeDpDt_(chemistry_.lookupOrDefault("includeDpDt", true)),
    deltaPDF_(chemistry_.lookupOrDefault("deltaPDF", false)),
    errMaxBetaPDF_(chemistry_.lookupOrDefault("errMaxBetaPDF", 2.0)),
    integrateSootInBetaPDF_(chemistry_.lookupOrDefault("integrateSootInBetaPDF", false)),
    writeBetaPDFStats_(chemistry_.lookupOrDefault("writeBetaPDFStats", false)),
    useInterpolationForBetaPDFIntegration_(chemistry_.lookupOrDefault("useInterpolationForBetaPDFIntegration", false)),
    correctMeshError_(chemistry_.lookupOrDefault("correctMeshError", true)),


    interpolationMethod_("graded"),
    nUniformIntervals_(1),
    nInterpolationLevels_(10),
    epsilonPdfInterp_(pow(1.0, -nInterpolationLevels_)),

    NPdfInterp_(20),
    MPdfInterp_(50),
    maxMeshError_(1e-3),
    zArrayInterp_(0),

    pdfIntegrationMethod_("trapezoid"),

    segZ2Min_(1e-4),
    segZ2Max_(1.0),
    maxAlphaBetaValue_(1000.0),
    coarseFuelInterpolation_(true),

    coeffZStoichForVirtualSpecies_(4.0),
    useCpCvRatioInVirtualSpecies_(false),

    hydrogenVirtualFuel_(false),
    limitMixingEnthalpy_(chemistry_.lookupOrDefault("limitMixingEnthalpy", true)),
    
    equationsInLog_(chemistry_.lookupOrDefault("limitMixingEnthalpy", false))


{

    Info    << nl << "Multiple representative interactive flamelet combustion model."
            << nl
            << "Implementation dedicated to Prof. Norbert Peters (1942-2015)" << nl << endl;

    Info << "\nCreating flamelet " << flameletIndex << endl;

    Info << "Check" << endl;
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

    if(chemistry_.found("coeffZStoichForVirtualSpecies"))
    {
        coeffZStoichForVirtualSpecies_ = readScalar(chemistry_.lookup("coeffZStoichForVirtualSpecies"));
    }
    if(chemistry_.found("useCpCvRatioInVirtualSpecies"))
    {
        useCpCvRatioInVirtualSpecies_ = Switch(chemistry_.lookup("useCpCvRatioInVirtualSpecies"));
    }


    if(chemistry_.found("coarseFuelInterpolation"))
    {
        coarseFuelInterpolation_ = readLabel(chemistry_.lookup("coarseFuelInterpolation"));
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
    (chemistry_.found("maxMeshError"))
    {
        maxMeshError_ = readScalar(chemistry_.lookup("maxMeshError"));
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

    if(chemistry_.found("interpolationMethod"))
    {
        interpolationMethod_ = word(chemistry_.lookup("interpolationMethod"));
        if(interpolationMethod_ == "uniform")
        {
            nUniformIntervals_ = readLabel(chemistry_.lookup("interpolationMethod"));
        }

        if(interpolationMethod_ == "uniform")
        {
            Info << "selecting " <<  interpolationMethod_ << " interpolation method" << endl;
        }
        else if(interpolationMethod_ == "graded")
        {
            Info << "selecting " <<  interpolationMethod_ << " interpolation method" << endl;
        }
        else
        {
            FatalErrorIn("unknown interpolation method ") << interpolationMethod_ << abort(FatalError) << endl;
        }
    }

    if(chemistry_.found("pdfIntegrationMethod"))
    {
        pdfIntegrationMethod_ = word(chemistry_.lookup("pdfIntegrationMethod"));

        if(pdfIntegrationMethod_ == "trapeziod")
        {
            Info << "selecting " <<  pdfIntegrationMethod_ << " interpolation method" << endl;
        }
        else if(pdfIntegrationMethod_ == "Simpson")
        {
            Info << "selecting " <<  pdfIntegrationMethod_ << " interpolation method" << endl;
        }
        else
        {
            FatalErrorIn("unknown integrationMethod method ") << pdfIntegrationMethod_ << abort(FatalError) << endl;
        }
    }

    Info << "end constructor RIF" << endl;

    setParallelVectors();
    setInterpolationVectors();

    Info << "Max T flamelet : " << max(T_).value() << endl;;

    forAll(RR_, i)
    {
        RR_.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    "RRi"+Y()[i].name(),
                    regionMesh().time().timeName(),
                    regionMesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                regionMesh(),
                dimensionedScalar("zero", dimDensity/dimTime, 0.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );
    }


    Info << "end constructor RIF" << endl;

}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

RIF::~RIF()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //


void RIF::updateP()
{

    //Pout << "updating p" << endl;

    p_ = dimensionedScalar("press", dimPressure, pAv());

//    p_.internalField() = pAv();
//    p_.correctBoundaryConditions();
}


const PtrList<volScalarField>& RIF::Y() const
{
    return Y_;
}

PtrList<volScalarField>& RIF::Y()
{
    return Y_;
}

bool RIF::isActive(const volScalarField& Z) const
{

//    scalar maxZ = max(Z.internalField());

//    if(max(Z).value() > 1e-10)
    if(max(Z).value() > 1e-10)
    {
        return true;
    }
    else
    {
        return false;
    }
}

void RIF::cloneFlamelet(const autoPtr<flameletCombustionModel>& Fm)
{

    Info << "cloning species" << endl;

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

    Info << "cloning enthalpy" << endl;

    const volScalarField& hsclone = Fm().thermo().he();
    volScalarField& hs = thermo().he();
    forAll(hs, celli)
    {
        hs[celli] = hsclone[celli];
    }

    volScalarField::Boundary& bhs = hs.boundaryFieldRef();

    forAll(hs.boundaryField(), patchi)
    {
        forAll(hs.boundaryField()[patchi], facei)
        {
            bhs[patchi][facei] = hsclone.boundaryField()[patchi][facei] ;
        }
    }

    Info << "cloning boundary temperature" << endl;

    volScalarField& Tsource = const_cast<volScalarField&>
    (
        Fm().regionMesh().lookupObject<volScalarField>("T")
    );

    volScalarField& Ttarget = const_cast<volScalarField&>
    (
        regionMesh().lookupObject<volScalarField>("T")
    );

    volScalarField::Boundary& bTtarget = Ttarget.boundaryFieldRef();

    forAll(Ttarget.boundaryField(), patchi)
    {
        forAll(Ttarget.boundaryField()[patchi], facei)
        {
            bTtarget[patchi][facei] = Tsource.boundaryField()[patchi][facei] ;
        }
    }

    Info << "Cloning, pre correcting thermo, max T cloned = " << max(thermo_.T()) << ", max T parent = " << max(Fm().thermo().T()).value() << endl;

    thermo_.correct();

    Info << "Cloning, post correcting thermo, max T cloned = " << max(thermo_.T()) << ", max T parent = " << max(Fm().thermo().T()).value() << endl;

    Info << "return" << endl;

}


wordList RIF::flameletSpecies() const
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

