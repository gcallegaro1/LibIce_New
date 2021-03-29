// The FOAM Project // File: lateralValves.H
/*
-------------------------------------------------------------------------------
 =========         | Class Interface
 \\      /         |
  \\    /          | Name:   lateralValves
   \\  /           | Family: engine
    \\/            |
    F ield         | FOAM version: 2.3
    O peration     |
    A and          | Copyright (C) 1991-2004 Nabla Ltd.
    M anipulation  |          All Rights Reserved.
-------------------------------------------------------------------------------
CLASS
    Fusco

DESCRIPTION

AUTHOR


*/
// ------------------------------------------------------------------------- //

#include "Fusco.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "specie.H"
#include "mathematicalConstants.H"

namespace Foam
{
    defineTypeNameAndDebug(Fusco, 0);
    addToRunTimeSelectionTable(sootModel, Fusco, dictionary);


// * * * * * * * * * * * * * * * * Static Data Members  * * * * * * * * * * * * * * //

    dimensionedScalar Fusco::mwC_ = dimensionedScalar("mwC", dimensionSet(1, 0, 0, 0, -1, 0, 0), 12.011);
    dimensionedScalar Fusco::mwO2_ = dimensionedScalar("mwO2", dimensionSet(1, 0, 0, 0, -1, 0, 0), 31.998);
    dimensionedScalar Fusco::Na_ = dimensionedScalar("Na", dimensionSet(0, 0, 0, 0, -1, 0, 0), 6.023e+23);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Fusco::Fusco
(
    const dictionary& dict,
    const psiReactionThermo& ct,
    const volScalarField& rho,
    const volVectorField& U,
    const surfaceScalarField& phi,
    const compressible::momentumTransportModel& turbulence
)
:
    sootModel(dict, ct, rho, U, phi, turbulence),
    coeffsDict_(dict.subDict(typeName + "Coeffs")),

    soot_
    (
        IOobject
        (
            "soot",
            rho_.time().timeName(),
            rho_.mesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        rho_.mesh()
    ),

    cC2H2_
    (
        IOobject
        (
            "cC2H2",
            rho_.time().timeName(),
            rho_.mesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        rho_.mesh()
    ),

    cNp_
    (
        IOobject
        (
            "cNp",
            rho_.time().timeName(),
            rho_.mesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        rho_.mesh()
    ),

    cPR_
    (
        IOobject
        (
            "cPR",
            rho_.time().timeName(),
            rho_.mesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        rho_.mesh()
    ),

    fv_
    (
        IOobject
        (
            "fv",
            rho_.time().timeName(),
            rho_.mesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        rho_.mesh()
    ),


    T_(psiReactionThermo_.T()),

    R1_(coeffsDict_.subDict("R1")),
    R2_(coeffsDict_.subDict("R2")),
    R3_(coeffsDict_.subDict("R3")),
    R4_(coeffsDict_.subDict("R4")),
    R5_(coeffsDict_.subDict("R5")),
    R6_(coeffsDict_.subDict("R6")),
    Ra_(coeffsDict_.subDict("Ra")),
    Rb_(coeffsDict_.subDict("Rb")),
    Rt_(coeffsDict_.subDict("Rt")),
    Rz_(coeffsDict_.subDict("Rz")),

    kK_(readScalar(coeffsDict_.lookup("kK"))),
    Ds_(readScalar(coeffsDict_.lookup("Ds"))),

    mwSoot_(coeffsDict_.lookup("mwSoot")),
    mwFuel_(coeffsDict_.lookup("mwFuel")),
    mwPR_(coeffsDict_.lookup("mwPR")),
    rhoSoot_(coeffsDict_.lookup("rhoSoot")),
    m_(readScalar(coeffsDict_.lookup("m"))),

    fuelName_(coeffsDict_.lookup("fuelName"))

{}

// * * * * * * * * * * * * * * * * Destructors  * * * * * * * * * * * * * * //

Fusco::~Fusco()
{}

// * * * * * * * * * * * * *  Member Functions  * * * * * * * * * * * //



void Fusco::calculate()
{

    volScalarField cO2 =
    psiReactionThermo_.rho()*psiReactionThermo_.composition().Y("O2")/mwO2_;

    volScalarField pO2 = cO2*T_*specie::RR/101325.0;

    volScalarField cFuel =
    psiReactionThermo_.rho()*psiReactionThermo_.composition().Y(fuelName_)/mwFuel_;


#   include "FuscoReactionRates.H"
#   include "NagleStricklandConstableRR.H"

   forAll(rho_,celli)
   {
        if(T_[celli] < 1200.0)
        {
            tR1[celli] = 0.0;
            tR2[celli] = 0.0;
            tR3[celli] = 0.0;
            tR4[celli] = 0.0;
            tR6[celli] = 0.0;
            tR5[celli] = 0.0;
            tR7[celli] = 0.0;
            tR8[celli] = 0.0;

        }
    }

// Equation for the particle density [particles/cm3]

    Info << "Max Np pre " << max(cNp_) << endl;
    Info << "Min Np pre " << min(cNp_) << endl;


    solve
    (
        fvm::ddt(cNp_)
      + fvm::div(phi_/fvc::interpolate(rho_), cNp_)
      - fvm::laplacian(((psiReactionThermo_.mu()+ turbulence_.muEff()/Sct_))/rho_, cNp_, "laplacian(muEff,soot)")
      ==
        Na_* tR5 - tR8,
        "Yi"
    );

    Info << "Max Np " << max(cNp_) << endl;
    Info << "Min Np " << min(cNp_) << endl;

    cNp_.max(0.0);



// Equation for the soot precursor radical concentration [mol/cm3]
    Info << "Max PR pre " << max(cPR_) << endl;
    Info << "Min PR pre " << min(cPR_) << endl;

    solve
    (
        fvm::ddt(cPR_)
      + fvm::div(phi_/fvc::interpolate(rho_), cPR_)
      - fvm::laplacian(((psiReactionThermo_.mu()+ turbulence_.muEff()/Sct_))/rho_, cPR_, "laplacian(muEff,soot)")
      ==
        (tR1-tR3-tR5),
        "Yi"
    );
    Info << "Max PR " << max(cPR_) << endl;
    Info << "Min PR " << min(cPR_) << endl;

    cPR_.max(0.0);

// Equation for acetylene concentration [mol/cm3]
    Info << "Max C2H2 pre " << max(cC2H2_) << endl;
    Info << "Min C2H2 pre " << min(cC2H2_) << endl;

    solve
    (
        fvm::ddt(cC2H2_)
      + fvm::div(phi_/fvc::interpolate(rho_), cC2H2_)
      - fvm::laplacian(((psiReactionThermo_.mu()+ turbulence_.muEff()/Sct_))/rho_, cC2H2_, "laplacian(muEff,soot)")
      ==
        (tR2-tR4-tR6),
        rho_.mesh().solver("Yi")
    );

    Info << "Max C2H2 " << max(cC2H2_) << endl;
    Info << "Min C2H2 " << min(cC2H2_) << endl;

    cC2H2_.max(0.0);


// Equation for the soot volume fraction [cm3/cm3]
    Info << "Max fv pre = " << max(fv_) << endl;
    Info << "Min fv pre = " << min(fv_) << endl;

    solve
    (
        fvm::ddt(fv_)
      + fvm::div(phi_/fvc::interpolate(rho_), fv_)
      - fvm::laplacian(((psiReactionThermo_.mu()+ turbulence_.muEff()/Sct_))/rho_, fv_, "laplacian(muEff,soot)")
      ==
        (1.0e-3*tR5*mwPR_+1.0e-3*tR6*mwC_-1.0e-3*tR7*mwC_)/(rhoSoot_*1e-6),
        "Yi"
    );

    Info << "Max fv = " << max(fv_) << endl;
    Info << "Min fv = " << min(fv_) << endl;

    fv_.max(0.0);

// Soot mass fraction [kg_soot/kg_tot]

    soot_ = rhoSoot_ * fv_ / rho_;

    Info << "Max soot = " << max(soot_) << endl;
    Info << "Min soot = " << min(soot_) << endl;

}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
