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

#include "LeungLindstedtJones.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "specie.H"
#include "PtrList.H"
#include "mathematicalConstants.H"
#include "multiComponentMixture.H"

namespace Foam
{
    defineTypeNameAndDebug(LeungLindstedtJones, 0);
    addToRunTimeSelectionTable(sootModel, LeungLindstedtJones, dictionary);


// * * * * * * * * * * * * * * * * Static Data Members  * * * * * * * * * * * * * * //

    dimensionedScalar LeungLindstedtJones::mwC_ = dimensionedScalar("mwC", dimensionSet(1, 0, 0, 0, -1, 0, 0), 12.011);
    dimensionedScalar LeungLindstedtJones::mwO2_ = dimensionedScalar("mwO2", dimensionSet(1, 0, 0, 0, -1, 0, 0), 31.998);
    dimensionedScalar LeungLindstedtJones::mwOH_ = dimensionedScalar("mwOH", dimensionSet(1, 0, 0, 0, -1, 0, 0), 17.007);
    dimensionedScalar LeungLindstedtJones::mwO_ = dimensionedScalar("mwO", dimensionSet(1, 0, 0, 0, -1, 0, 0), 15.999); //O oxydation
    dimensionedScalar LeungLindstedtJones::Na_ = dimensionedScalar("Na", dimensionSet(0, 0, 0, 0, -1, 0, 0), 6.023e+26);
    dimensionedScalar LeungLindstedtJones::RR_ = dimensionedScalar("RR", dimensionSet(1, 2, -2, -1, -1, 0, 0), 8314.472);



// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

LeungLindstedtJones::LeungLindstedtJones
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
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        rho_.mesh(),
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    cNp_
    (
        IOobject
        (
            "cNp",
            rho_.time().timeName(),
            rho_.mesh(),
            //IOobject::MUST_READ,
            //IOobject::AUTO_WRITE
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        rho_.mesh(),
        dimensionedScalar("zero", dimMoles/dimVol,0.0),
        zeroGradientFvPatchScalarField::typeName
    ),


    rhosFv_
    (
        IOobject
        (
            "rhosFv",
            rho_.time().timeName(),
            rho_.mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        rho_.mesh(),
        dimensionedScalar("zero", dimDensity,0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    fv_
    (
        IOobject
        (
            "fv",
            rho_.time().timeName(),
            rho_.mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        rho_.mesh(),
        dimensionedScalar("zero",dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    consPrec_
    (
        IOobject
        (
            "consPrec",
            rho_.time().timeName(),
            rho_.mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        rho_.mesh(),
        dimensionedScalar("zero", dimless,0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    consO2_
    (
        IOobject
        (
            "consO2",
            rho_.time().timeName(),
            rho_.mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        rho_.mesh(),
        dimensionedScalar("zero", dimless,0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    consOH_
    (
        IOobject
        (
            "consOH",
            rho_.time().timeName(),
            rho_.mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        rho_.mesh(),
        dimensionedScalar("zero", dimless,0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    // O oxydation
    consO_
    (
        IOobject
        (
            "consO",
            rho_.time().timeName(),
            rho_.mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        rho_.mesh(),
        dimensionedScalar("zero", dimless,0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    consumeOxidizer_(coeffsDict_.lookup("consumeOxidizer")),
    consumePrecursor_(coeffsDict_.lookup("consumePrecursor")),

    aAlpha_(coeffsDict_.lookupOrDefault("aAlpha", dimensionedScalar("aAlpha", dimless/dimTime, 1.0e4))), // 54.0   10.0e4-square
    TaAlpha_(coeffsDict_.lookupOrDefault("TaAlpha", dimensionedScalar("TaAlpha", dimTemperature, 21100))), // 21100
    lAlpha_(coeffsDict_.lookupOrDefault("lAlpha", dimensionedScalar("lAlpha", dimless, 1.0))), // 1.0 unity

    mBeta_(coeffsDict_.lookupOrDefault("mBeta", dimensionedScalar("mBeta", dimless, 1))), // 1.0 unity
    TaBeta_(coeffsDict_.lookupOrDefault("TaBeta", dimensionedScalar("TaBeta", dimTemperature, 12100))),
    nBeta_(coeffsDict_.lookupOrDefault("nBeta", dimensionedScalar("nBeta", dimless, 0.5))), // 1.0 unity
    Cbeta_(coeffsDict_.lookupOrDefault("Cbeta", dimensionedScalar("Cbeta", dimless, 9.0))), // 1.0 unity
    Mp_(coeffsDict_.lookupOrDefault("Mp", dimensionedScalar("Mp", dimMass/dimMoles, 12.00))),        //1200-square
    bBeta_(coeffsDict_.lookupOrDefault("bBeta", dimensionedScalar("bBeta",dimensionSet(0, 0.5, -1, 0, 0, 0, 0), 6.0e3))),

    Cmin_(coeffsDict_.lookupOrDefault("Cmin", dimensionedScalar("Cmin", dimless, 100))),

    cGamma_(coeffsDict_.lookupOrDefault("cGamma", dimensionedScalar("cGamma",dimensionSet(0, -1, 1, 0.5, 0, 0, 0), 1.27e-2))),
    Gamma_(coeffsDict_.lookupOrDefault("Gamma", dimensionedScalar("Gamma",dimensionSet(0, 0, 0, 0, 0, 0, 0),  0.1))),

//    Coxi_(coeffsDict_.lookupOrDefault("Coxi", dimensionedScalar("Coxi",dimensionSet(0, 0, 0, 0, 0, 0, 0), 0.015))),
    Coxi_(coeffsDict_.lookupOrDefault("Coxi", dimensionedScalar("Coxi",dimless, 1.00))),//   0.25-square
    //cOmegaOH_(coeffsDict_.lookupOrDefault("Comega", dimensionedScalar("cOmegaOH",dimensionSet(1, 1, -1, -0.5, -1, 0, 0), 0))),
    cOmegaOH_(coeffsDict_.lookupOrDefault("cOmegaOH", dimensionedScalar("cOmegaOH",dimensionSet(1, 1, -1, -0.5, -1, 0, 0), 0))),
    etaColl_(coeffsDict_.lookupOrDefault("etaColl", dimensionedScalar("etaColl",dimensionSet(0, 0, 0, 0, 0, 0, 0), 1.0))), //0.014-suqare

    includeOOxidation_(coeffsDict_.lookupOrDefault("includeOOxidation",true)),
    cOmegaO_(coeffsDict_.lookupOrDefault("cOmegaO", dimensionedScalar("cOmegaO",dimensionSet(1, 1, -1, -0.5, -1, 0, 0), 55.4))), //Guo
    etaCollO_(coeffsDict_.lookupOrDefault("etaCollO", dimensionedScalar("etaCollO",dimensionSet(0, 0, 0, 0, 0, 0, 0), 0.5))), //Guo


    kA_a_(coeffsDict_.lookupOrDefault("kA_a", dimensionedScalar("kA_a",dimensionSet(0, 0, 0, 0, 0, 0, 0), 20.0))),
    kA_Ta_(coeffsDict_.lookupOrDefault("kA_Ta", dimensionedScalar("kA_Ta",dimensionSet(0, 0, 0, 1, 0, 0, 0), -15098.0))),

    kB_a_(coeffsDict_.lookupOrDefault("kB_a", dimensionedScalar("kB_a",dimensionSet(0, 0, 0, 0, 0, 0, 0), 4.46e-3))),
    kB_Ta_(coeffsDict_.lookupOrDefault("kB_Ta", dimensionedScalar("kB_Ta",dimensionSet(0, 0, 0, 1, 0, 0, 0), -7650.0))),

    kT_a_(coeffsDict_.lookupOrDefault("kT_a", dimensionedScalar("kT_a",dimensionSet(1, -1, -2, 0, 0, 0, 0), 1.51e5))),
    kT_Ta_(coeffsDict_.lookupOrDefault("kT_Ta", dimensionedScalar("kT_Ta",dimensionSet(0, 0, 0, 1, 0, 0, 0), -48817.0))),

    kZ_a_(coeffsDict_.lookupOrDefault("kZ_a", dimensionedScalar("kZ_a",dimensionSet(-1, 1, 2, 0, 0, 0, 0), 21.3))),
    kZ_Ta_(coeffsDict_.lookupOrDefault("kZ_Ta", dimensionedScalar("kZ_Ta",dimensionSet(0, 0, 0, 1, 0, 0, 0), 2063.0))),

    kLBT_a_(coeffsDict_.lookupOrDefault("kLBT_a", dimensionedScalar("kLBT_a",dimensionSet(0, -1, 1, 0.5, 0, 0, 0), 1.085e5))),
    kLBT_Ta_(coeffsDict_.lookupOrDefault("kLBT_Ta", dimensionedScalar("kLBT_Ta",dimensionSet(0, 0, 0, 1, 0, 0, 0), -19778))),

    includeO2Oxidation_(coeffsDict_.lookupOrDefault("includeO2Oxidation",true)),
    cOmegaO2_(coeffsDict_.lookupOrDefault("cOmegaO2", dimensionedScalar("c6Ox",dimensionSet(0, 1, -1, 0, 0, 0, 0), 1e4))), //8903.51  3.e4   0-suqare  0.1e5
    TaOx_(coeffsDict_.lookupOrDefault("TaOx", dimensionedScalar("TaOx",dimensionSet(0, 0, 0, 1, 0, 0, 0), 19680))),  //19778

    carbonInPrecursor_(0),

    T_(psiReactionThermo_.T()),

    rhos_(coeffsDict_.lookupOrDefault("rhos", dimensionedScalar("rhos",dimMass/dimVol, 2000))),
    precursor_(coeffsDict_.lookup("precursor")),

    sootOxModel_(coeffsDict_.lookup("sootOxModel")),

    useOutputSpecies_(coeffsDict_.lookupOrDefault("useOutputSpecies",false)),
    wPrecursor_(coeffsDict_.lookup("wPrecursor")),
    wOxidizer_(coeffsDict_.lookup("wOxidizer")),

    ScSoot_(coeffsDict_.lookupOrDefault("ScSoot", Sct_)),

    writeSootSourceTerms_(coeffsDict_.lookupOrDefault("writeSootSourceTerms", false)),

    gasProperties_(psiReactionThermo_.composition().Y().size())


{

    dictionary thermoType(psiReactionThermo_.subDict("thermoType"));
    word mixtureType(thermoType.lookup("mixture"));

    forAll(gasProperties_, i)
    {
        gasProperties_.set
        (
            i,
            new gasHThermoPhysics
            (
                psiReactionThermo_.subDict(psiReactionThermo_.composition().Y()[i].name())                /*
                dynamic_cast<const multiComponentMixture<gasHThermoPhysics>&>
                    (psiReactionThermo_).specieThermos()[i]
                */                    
            )
        );
    }


    if(consumePrecursor_)
    {
        Info << "LeungLindstedtJones::LeungLindstedtJones, soot precursor consumption will be included" << endl;
        carbonInPrecursor_ = readScalar(coeffsDict_.lookup("carbonInPrecursor"));
    }

    if(consumeOxidizer_)
    {
        Info << "LeungLindstedtJones::LeungLindstedtJones, soot oxidizers consumption will be included" << endl;
    }

}

// * * * * * * * * * * * * * * * * Destructors  * * * * * * * * * * * * * * //

LeungLindstedtJones::~LeungLindstedtJones()
{}

// * * * * * * * * * * * * *  Member Functions  * * * * * * * * * * * //


void LeungLindstedtJones::calculate()
{

#   include "LeungLindstedtJonesFields.H"

    //Info << "pre solve cNp" << endl;

    solve
    (
        fvm::ddt(cNp_)
      + fvm::div(phi_/fvc::interpolate(rho_), cNp_)
      - fvm::laplacian(((psiReactionThermo_.mu()+ turbulence_.mut()/ScSoot_))/rho_, cNp_, "laplacian(muEff,soot)")
      - fvc::laplacian(((psiReactionThermo_.mu()+ turbulence_.mut()/ScSoot_))*cNp_,1/rho_ , "laplacian(muEff,soot)")
      ==
        nucleation
     - fvm::Sp(coagulation * cNp_ , cNp_),
   //  - coagulation,
        "Yi"
    );

    cNp_.max(0.0);

    //Info << "pre solve rhosFv" << endl;

    //volScalarField sootConv("sootConv",fvm::div(phi_/fvc::interpolate(rho_), rhosFv_) );
    volScalarField sootConvectionTerm = fvc::div(phi_/fvc::interpolate(rho_), rhosFv_);


    solve
    (
        fvm::ddt(rhosFv_)
      + fvm::div(phi_/fvc::interpolate(rho_), rhosFv_)
      - fvm::laplacian(((psiReactionThermo_.mu()+ turbulence_.mut()/ScSoot_))/rho_, rhosFv_, "laplacian(muEff,soot)")
      - fvc::laplacian(((psiReactionThermo_.mu()+ turbulence_.mut()/ScSoot_))*rhosFv_,1/rho_ , "laplacian(muEff,soot)")
      ==
        nucleationForRhosFv
      + surfGrowth
      - fvDestr
      - fvDestrO2
      - fvDestrO
        ,
        "Yi"
    );

    rhosFv_.max(0.0);
    fv_ = rhosFv_ / rhos_;

    soot_ = rhosFv_ /(rho_)  ;

/*
    solve
    (
        fvm::ddt(cNp_)
      + fvm::div(phi_/fvc::interpolate(rho_), cNp_)
      - fvm::laplacian(((psiReactionThermo_.mu()+ turbulence_.mut()/ScSoot_))/rho_, cNp_, "laplacian(muEff,soot)")
      - fvc::laplacian(((psiReactionThermo_.mu()+ turbulence_.mut()/ScSoot_))*cNp_,1/rho_ , "laplacian(muEff,soot)")
      ==
        nucleation
     - fvm::Sp(coagulation * cNp_ , cNp_),
   //  - coagulation,
        "Yi"
    );
*/

    if(consumeOxidizer_)
    {

        solve
        (
            fvm::ddt(rho_, consO2_)
          + fvm::div(phi_, consO2_)
          - fvm::laplacian(psiReactionThermo_.mu()+ turbulence_.mut()/Sct_, consO2_)
          ==
            fvDestrO2*mwO2_/mwC_
            ,
            "Yi"
        );

        solve
        (
            fvm::ddt(rho_, consOH_)
          + fvm::div(phi_, consOH_)
          - fvm::laplacian(psiReactionThermo_.mu()+ turbulence_.mut()/Sct_, consOH_)
          ==
            fvDestr*mwOH_/mwC_
            ,
            "Yi"
        );

        solve
        (
            fvm::ddt(rho_, consO_)
          + fvm::div(phi_, consO_)
          - fvm::laplacian(psiReactionThermo_.mu()+ turbulence_.mut()/Sct_, consO_)
          ==
            fvDestrO*mwO_/mwC_
            ,
            "Yi"
        );

        //Info << "consO2 Max = " << max(consO2_).value() << endl;
        //Info << "consOH Max = " << max(consOH_) << endl;
        //Info << "consO Max = " << max(consO_) << endl;

        //Info << "consO2 Min = " << min(consO2_).value() << endl;
        //Info << "consOH Min = " << min(consOH_) << endl;
        //Info << "consO Min = " << min(consO_) << endl;

    }

    if(consumePrecursor_)
    {
        solve
        (
            fvm::ddt(rho_, consPrec_)
          + fvm::div(phi_, consPrec_)
          - fvm::laplacian(psiReactionThermo_.mu()+ turbulence_.mut()/Sct_, consPrec_)
          ==
             //nucleationForRhosFv * wPrecursor_/(mwC_*carbonInPrecursor_)
             //+ surfGrowth * wPrecursor_/(mwC_*carbonInPrecursor_)
             nucleationForRhosFv * wPrecursor_*carbonInPrecursor_/(mwC_)
             + surfGrowth * wPrecursor_*carbonInPrecursor_/(mwC_)
            ,
            "Yi"
        );
    }

    if(soot_.time().outputTime() && writeSootSourceTerms_)
    {

        volScalarField sootFormationRate("fvForm", nucleationForRhosFv+surfGrowth);
        volScalarField sootNucleation("fvNuc", nucleationForRhosFv);
        volScalarField sootSurfGrowth("fvSG", surfGrowth);
        volScalarField sootOxidationRate("fvOxi",fvDestr );
        volScalarField sootO2OxidationRate("fvOxiO2",fvDestrO2 );
        volScalarField sootOOxidationRate("fvOxiO",fvDestrO );


        consPrec_.write();
        consO2_.write();
        consOH_.write();
        consO_.write();
        sootFormationRate.write();
        sootNucleation.write();
        sootSurfGrowth.write();
        sootOxidationRate.write();
        sootO2OxidationRate.write();
        sootOOxidationRate.write();
        sootConvectionTerm.write();

    }

}



void LeungLindstedtJones::calculateFlamelet(const volScalarField& Chi)
{

/*
#   include "LeungLindstedtJonesFields.H"

    solve
    (
        fvm::ddt(cNp_)
      - fvm::laplacian(0.5 * Chi*dimensionedScalar("one", dimLength*dimLength, 1.0), cNp_)
      + (fvc::grad(cNp_) & fvc::grad(0.5 * Chi*dimensionedScalar("one", dimLength*dimLength, 1.0)))
      ==
        alpha
      - fvm::Sp(beta * cNp_ , cNp_),
        rho_.mesh().solver("Yi")
    );


    Info << "Max Np " << max(cNp_) << endl;
    Info << "Min Np " << min(cNp_) << endl;
    cNp_.max(0.0);

    solve
    (
        fvm::ddt(rhosFv_)
      - fvm::laplacian(0.5 * Chi*dimensionedScalar("one", dimLength*dimLength, 1.0), cNp_)
      + (fvc::grad(cNp_) & fvc::grad(0.5 * Chi*dimensionedScalar("one", dimLength*dimLength, 1.0)))
      ==
        gamma * cNp_ * Na_
      + delta
      - fvDestr
        ,
        rho_.mesh().solver("Yi")
    );

    rhosFv_.max(0.0);

    soot_ = rhosFv_ /(rho_);
*/

}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
