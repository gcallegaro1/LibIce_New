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

#include "Moss.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "specie.H"
#include "PtrList.H"
#include "mathematicalConstants.H"
#include "multiComponentMixture.H"

namespace Foam
{
    defineTypeNameAndDebug(Moss, 0);
    addToRunTimeSelectionTable(sootModel, Moss, dictionary);


// * * * * * * * * * * * * * * * * Static Data Members  * * * * * * * * * * * * * * //

    dimensionedScalar Moss::mwC_ = dimensionedScalar("mwC", dimensionSet(1, 0, 0, 0, -1, 0, 0), 12.011);
    dimensionedScalar Moss::mwO2_ = dimensionedScalar("mwO2", dimensionSet(1, 0, 0, 0, -1, 0, 0), 31.998);
    dimensionedScalar Moss::mwOH_ = dimensionedScalar("mwOH", dimensionSet(1, 0, 0, 0, -1, 0, 0), 17.007);
    dimensionedScalar Moss::Na_ = dimensionedScalar("Na", dimensionSet(0, 0, 0, 0, -1, 0, 0), 6.023e+26);
    dimensionedScalar Moss::RR_ = dimensionedScalar("RR", dimensionSet(1, 2, -2, -1, -1, 0, 0), 8314.472);



// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Moss::Moss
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

    Calpha_(coeffsDict_.lookupOrDefault("Calpha", dimensionedScalar("Calpha", dimensionSet(-2, 3, -1, -0.5, 1, 0, 0), 6e6))),

    Talpha_(coeffsDict_.lookupOrDefault("Talpha", dimensionedScalar("Talpha",dimensionSet(0, 0, 0, 1, 0, 0, 0), 46.1e3))),

    Cbeta_(coeffsDict_.lookupOrDefault("Cbeta", dimensionedScalar("Cbeta",dimensionSet(0, 3, -1, -0.5, -1, 0, 0), 2.25e15))),
    Cgamma_(coeffsDict_.lookupOrDefault("Cgamma", dimensionedScalar("Cgamma",dimensionSet(0, 3, -1, -0.5, 0, 0, 0), 6.3e-14))),
    Tgamma_(coeffsDict_.lookupOrDefault("Tgamma", dimensionedScalar("Tgamma",dimensionSet(0, 0, 0, 1, 0, 0, 0), 12.6e3))),

    Cdelta_(coeffsDict_.lookupOrDefault("Cdelta", dimensionedScalar("Cdelta",dimensionSet(1, 0, 0, 0, -1, 0, 0), 144))),

    cGamma_(coeffsDict_.lookupOrDefault("cGamma", dimensionedScalar("cGamma",dimensionSet(0, -1, 1, 0.5, 0, 0, 0), 1.27e-2))),
    Gamma_(coeffsDict_.lookupOrDefault("Gamma", dimensionedScalar("Gamma",dimensionSet(0, 0, 0, 0, 0, 0, 0),  0.1))),
    Coxi_(coeffsDict_.lookupOrDefault("Coxi", dimensionedScalar("Coxi",dimensionSet(0, -1, 1, 0, 0, 0, 0), 1.2e2))),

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

    T_(psiReactionThermo_.T()),

    rhos_(coeffsDict_.lookupOrDefault("rhos", dimensionedScalar("rhos",dimensionSet(1, -3, 0, 0, 0, 0, 0), 1800))),
    precursor_(coeffsDict_.lookup("precursor")),

    sootOxModel_(coeffsDict_.lookup("sootOxModel")),

    useOutputSpecies_(coeffsDict_.lookupOrDefault("useOutputSpecies",false)),
    wPrecursor_(coeffsDict_.lookup("wPrecursor")),
    wOxidizer_(coeffsDict_.lookup("wOxidizer")),

    ScSoot_(coeffsDict_.lookupOrDefault("ScSoot", Sct_)),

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

Moss::~Moss()
{}

// * * * * * * * * * * * * *  Member Functions  * * * * * * * * * * * //


void Moss::calculate()
{

#   include "MossFields.H"

    Info << "pre solve cNp" << endl;

    solve
    (
        fvm::ddt(cNp_)
      + fvm::div(phi_/fvc::interpolate(rho_), cNp_)
      - fvm::laplacian(((psiReactionThermo_.mu()+ turbulence_.muEff()/ScSoot_))/rho_, cNp_, "laplacian(muEff,soot)")
      ==
        alpha
      - fvm::Sp(beta * cNp_ , cNp_),
        "Yi"
    );

    cNp_.max(0.0);

    Info << "pre solve rhosFv" << endl;

    solve
    (
        fvm::ddt(rhosFv_)
      + fvm::div(phi_/fvc::interpolate(rho_), rhosFv_)
      - fvm::laplacian(((psiReactionThermo_.mu()+ turbulence_.muEff()/ScSoot_))/rho_, rhosFv_, "laplacian(muEff,soot)")
      ==
        gamma * cNp_ * Na_
      + delta
      - fvDestr
        ,
        "Yi"
    );

    rhosFv_.max(0.0);

    soot_ = rhosFv_ /(rho_)  ;
}



void Moss::calculateFlamelet(const volScalarField& Chi)
{

/*
#   include "MossFields.H"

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
