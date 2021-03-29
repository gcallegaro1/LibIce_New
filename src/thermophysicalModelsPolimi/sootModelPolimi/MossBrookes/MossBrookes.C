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

#include "MossBrookes.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "specie.H"
#include "multiComponentMixture.H"
#include "PtrList.H"
#include "mathematicalConstants.H"

namespace Foam
{
    defineTypeNameAndDebug(MossBrookes, 0);
    addToRunTimeSelectionTable(sootModel, MossBrookes, dictionary);


// * * * * * * * * * * * * * * * * Static Data Members  * * * * * * * * * * * * * * //

    dimensionedScalar MossBrookes::mwC_ = dimensionedScalar("mwC", dimensionSet(1, 0, 0, 0, -1, 0, 0), 12.011);
    dimensionedScalar MossBrookes::mwO2_ = dimensionedScalar("mwO2", dimensionSet(1, 0, 0, 0, -1, 0, 0), 31.998);
    dimensionedScalar MossBrookes::mwOH_ = dimensionedScalar("mwOH", dimensionSet(1, 0, 0, 0, -1, 0, 0), 17.007);
    dimensionedScalar MossBrookes::Na_ = dimensionedScalar("Na", dimensionSet(0, 0, 0, 0, -1, 0, 0), 6.023e+26);
    dimensionedScalar MossBrookes::RR_ = dimensionedScalar("RR", dimensionSet(1, 2, -2, -1, -1, 0, 0), 8314.472);



// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

MossBrookes::MossBrookes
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


    rhosFv_
    (
        IOobject
        (
            "rhosFv",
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
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        rho_.mesh(),
        dimensionedScalar("zero",dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    aAlpha_(coeffsDict_.lookupOrDefault("aAlpha", dimensionedScalar("aAlpha", dimless/dimTime, 54.0))), // 54.0
    TaAlpha_(coeffsDict_.lookupOrDefault("TaAlpha", dimensionedScalar("TaAlpha", dimTemperature, 21100))), // 21100
    lAlpha_(coeffsDict_.lookupOrDefault("lAlpha", dimensionedScalar("lAlpha", dimless, 1.0))), // 1.0 unity

    mBeta_(coeffsDict_.lookupOrDefault("mBeta", dimensionedScalar("mBeta", dimless, 2.0/3.0))), // 1.0 unity
//    mBeta_(coeffsDict_.lookupOrDefault("mBeta", dimensionedScalar("mBeta", dimless, 1))), // 1.0 unity
    TaBeta_(coeffsDict_.lookupOrDefault("TaBeta", dimensionedScalar("TaBeta", dimTemperature, 12100))),
    nBeta_(coeffsDict_.lookupOrDefault("nBeta", dimensionedScalar("nBeta", dimless, 1.0))), // 1.0 unity
    Cbeta_(coeffsDict_.lookupOrDefault("nBeta", dimensionedScalar("Cbeta", dimless, 1.0))), // 1.0 unity
    Mp_(coeffsDict_.lookupOrDefault("Mp", dimensionedScalar("Mp", dimMass/dimMoles, 144))),

    bBeta_
    (
        coeffsDict_.lookupOrDefault
        (
            "bBeta"
            ,
            dimensionedScalar
            (
                "bBeta"
                ,
                pow(Na_ , -1/3.0).dimensions()/dimTime * dimMass / dimMoles
                ,
                430.0
            )
        )
    ),

/*
    bBeta_
    (
        dimensionedScalar
        (
            "bBeta"
            ,
            pow(Na_ , 1-mBeta_.value()).dimensions()/dimTime * dimMass / dimMoles * dimLength
            ,
            coeffsDict_.lookupOrDefault("bBeta", 11700)
        )
    ),
*/

/*
    bBeta_
    (
        coeffsDict_.lookupOrDefault
        (
            dimensionedScalar
            (
                "bBeta"
                ,
//                pow(Na_ , -1/3.0).dimensions()/dimTime * dimMass / dimMoles
                pow(Na_ , 1-nBeta_.value()).dimensions()/dimTime * dimMass / dimMoles
                ,
                readScalar(coeffsDict_.lookup("bBeta"))
            )
            ,
            dimensionedScalar
            (
                "bBeta"
                ,
//                pow(Na_ , -1/3.0).dimensions()/dimTime * dimMass / dimMoles
                pow(Na_ , 1-nBeta_.value()).dimensions()/dimTime * dimMass / dimMoles
                ,
                11700
            )
        )
    ),
*/

    cGamma_(coeffsDict_.lookupOrDefault("cGamma", dimensionedScalar("cGamma",dimensionSet(0, -1, 1, 0.5, 0, 0, 0), 1.27e-2))),
    Gamma_(coeffsDict_.lookupOrDefault("Gamma", dimensionedScalar("Gamma",dimensionSet(0, 0, 0, 0, 0, 0, 0),  0.1))),

//    Coxi_(coeffsDict_.lookupOrDefault("Coxi", dimensionedScalar("Coxi",dimensionSet(0, 0, 0, 0, 0, 0, 0), 0.015))),
    Coxi_(coeffsDict_.lookupOrDefault("Coxi", dimensionedScalar("Coxi",dimensionSet(0, 0, 0, 0, 0, 0, 0), 1))),
    Comega_(coeffsDict_.lookupOrDefault("Comega", dimensionedScalar("Comega",dimensionSet(1, 1, -1, -0.5, -1, 0, 0), 105.8125))),
    etaColl_(coeffsDict_.lookupOrDefault("etaColl", dimensionedScalar("etaColl",dimensionSet(0, 0, 0, 0, 0, 0, 0), 0.04))),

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

    c6Ox_(coeffsDict_.lookupOrDefault("c6Ox", dimensionedScalar("c6Ox",dimensionSet(1, 1, -1, -0.5, -1, 0, 0), 8093.51))),
    TaOx_(coeffsDict_.lookupOrDefault("TaOx", dimensionedScalar("TaOx",dimensionSet(0, 0, 0, 1, 0, 0, 0), 19778))),


    T_(psiReactionThermo_.T()),

    rhos_(coeffsDict_.lookupOrDefault("rhos", dimensionedScalar("rhos",dimMass/dimVol, 1800))),
    precursor_(coeffsDict_.lookup("precursor")),

    sootOxModel_(coeffsDict_.lookup("sootOxModel")),

    useOutputSpecies_(coeffsDict_.lookupOrDefault("useOutputSpecies",false)),
    wPrecursor_(coeffsDict_.lookup("wPrecursor")),
    wOxidizer_(coeffsDict_.lookup("wOxidizer")),

    ScSoot_(coeffsDict_.lookupOrDefault("ScSoot", Sct_)),

    includeO2Oxidation_(coeffsDict_.lookupOrDefault("includeO2Oxidation",true)),

    gasProperties_(psiReactionThermo_.composition().Y().size())

{

    word mixtureType("reacting");

    if(coeffsDict_.found("mixtureType"))
    {
        mixtureType = word(coeffsDict_.lookup("mixtureType"));
    }

    forAll(gasProperties_, i)
    {
        gasProperties_.set
        (
            i,
            new gasHThermoPhysics
            (
                dynamic_cast<const multiComponentMixture<gasHThermoPhysics>&>
                    (psiReactionThermo_).specieThermos()[i]
            )
        );
    }


}

// * * * * * * * * * * * * * * * * Destructors  * * * * * * * * * * * * * * //

MossBrookes::~MossBrookes()
{}

// * * * * * * * * * * * * *  Member Functions  * * * * * * * * * * * //


void MossBrookes::calculate()
{

#   include "MossBrookesFields.H"

    Info << "pre solve cNp" << endl;



    solve
    (
        fvm::ddt(cNp_)
      + fvm::div(phi_/fvc::interpolate(rho_), cNp_)
//      - fvm::laplacian(((psiReactionThermo_.mu()+ turbulence_.muEff()/ScSoot_))/rho_, cNp_, "laplacian(muEff,soot)")
      - fvm::laplacian(((psiReactionThermo_.mu()+ turbulence_.muEff()/ScSoot_))/rho_, cNp_, "laplacian(muEff,soot)")
      - fvc::laplacian(((psiReactionThermo_.mu()+ turbulence_.muEff()/ScSoot_))*cNp_,1/rho_ , "laplacian(muEff,soot)")
      ==
        nucleation
      - fvm::Sp(coagulation * cNp_ , cNp_),
        "Yi"
    );



    cNp_.max(0.0);

    Info << "pre solve rhosFv" << endl;


    solve
    (
        fvm::ddt(rhosFv_)
      + fvm::div(phi_/fvc::interpolate(rho_), rhosFv_)
//      - fvm::laplacian(((psiReactionThermo_.mu()+ turbulence_.muEff()/ScSoot_))/rho_, rhosFv_, "laplacian(muEff,soot)")
      - fvm::laplacian(((psiReactionThermo_.mu()+ turbulence_.muEff()/ScSoot_))/rho_, rhosFv_, "laplacian(muEff,soot)")
      - fvc::laplacian(((psiReactionThermo_.mu()+ turbulence_.muEff()/ScSoot_))*rhosFv_,1/rho_ , "laplacian(muEff,soot)")
      ==
        nucleationForRhosFv
      + surfGrowth
      - fvDestr
      - fvDestrO2
        ,
        "Yi"
    );
    rhosFv_.max(0.0);


    fv_ = rhosFv_ / rhos_;

    soot_ = rhosFv_ /(rho_)  ;


    if(soot_.time().outputTime())
    {

        volScalarField sootFormationRate("fvForm", nucleationForRhosFv+surfGrowth);
        volScalarField sootNucleation("fvNuc", nucleationForRhosFv);
        volScalarField sootSurfGrowth("fvSG", surfGrowth);
        volScalarField sootOxidationRate("fvOxi",fvDestr );
        volScalarField sootO2OxidationRate("fvOxiO2",fvDestrO2 );

        sootFormationRate.write();
        sootNucleation.write();
        sootSurfGrowth.write();
        sootOxidationRate.write();
        sootO2OxidationRate.write();

    }

}



void MossBrookes::calculateFlamelet(const volScalarField& Chi)
{

/*
#   include "MossBrookesFields.H"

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
