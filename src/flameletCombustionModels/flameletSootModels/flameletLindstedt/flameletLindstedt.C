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

#include "flameletLindstedt.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "specie.H"
#include "multiComponentMixture.H"
#include "PtrList.H"
#include "mathematicalConstants.H"

namespace Foam
{
    defineTypeNameAndDebug(flameletLindstedt, 0);
    addToRunTimeSelectionTable(flameletSootModel, flameletLindstedt, dictionary);


// * * * * * * * * * * * * * * * * Static Data Members  * * * * * * * * * * * * * * //

    dimensionedScalar flameletLindstedt::mwC_ = dimensionedScalar("mwC", dimensionSet(1, 0, 0, 0, -1, 0, 0), 12.011);
    dimensionedScalar flameletLindstedt::mwO2_ = dimensionedScalar("mwO2", dimensionSet(1, 0, 0, 0, -1, 0, 0), 31.998);
    dimensionedScalar flameletLindstedt::mwOH_ = dimensionedScalar("mwOH", dimensionSet(1, 0, 0, 0, -1, 0, 0), 17.007);
    dimensionedScalar flameletLindstedt::Na_ = dimensionedScalar("Na", dimensionSet(0, 0, 0, 0, -1, 0, 0), 6.023e+26);
    dimensionedScalar flameletLindstedt::RR_ = dimensionedScalar("RR", dimensionSet(1, 2, -2, -1, -1, 0, 0), 8314.472);



// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

flameletLindstedt::flameletLindstedt
(
    const dictionary& dict,
    const psiReactionThermo& ct,
    const volScalarField& rho,
    const volScalarField& Chi
)
:
    flameletSootModel(dict, ct, rho, Chi),
    coeffsDict_(dict.subDict(typeName + "Coeffs")),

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

    Ms_(coeffsDict_.lookupOrDefault("Ms", dimensionedScalar("Ms", dimMass/dimMoles, 12.011))),
    A1_(coeffsDict_.lookupOrDefault("A1", dimensionedScalar("A1", dimless/dimTime, .1e5))),
    T1_(coeffsDict_.lookupOrDefault("T1", dimensionedScalar("T1", dimTemperature, 21000.0))),
    A2_(coeffsDict_.lookupOrDefault("A2", dimensionedScalar("A1", dimensionSet(0, 0.5, -1, 0, 0, 0, 0), .6e4))),
    T2_(coeffsDict_.lookupOrDefault("T2", dimensionedScalar("T2", dimTemperature, 12100.0))),
    A3_(coeffsDict_.lookupOrDefault("A3", dimensionedScalar("A3", dimensionSet(0, 1, -1, -0.5, 0, 0, 0), .1e5))),
    b3_(coeffsDict_.lookupOrDefault("b3", dimensionedScalar("b3", dimless, 0.5))),
    T3_(coeffsDict_.lookupOrDefault("T3", dimensionedScalar("T3", dimTemperature, 19680.0))),
    A6_(coeffsDict_.lookupOrDefault("A6", dimensionedScalar("A6", dimensionSet(0, 1, -1, -0.5, 0, 0, 0), 0.36))),
    b6_(coeffsDict_.lookupOrDefault("b6", dimensionedScalar("b6", dimless, 0.5))),
    Cmin_(coeffsDict_.lookupOrDefault("Cmin", dimensionedScalar("Cmin", dimless, 100))),
    Ca_(coeffsDict_.lookupOrDefault("Ca", dimensionedScalar("Ca", dimless, 9.0))),
    T_(psiReactionThermo_.T()),
    rhos_(coeffsDict_.lookupOrDefault("rhos", dimensionedScalar("rhos",dimMass/dimVol, 1800))),
    precursor_(coeffsDict_.lookup("precursor")),

    gasProperties_(psiReactionThermo_.composition().Y().size())
{

    word mixtureType("reacting");

    if(coeffsDict_.found("mixtureType"))
    {
        mixtureType = word(coeffsDict_.lookup("mixtureType"));
    }

    if(mixtureType == "reacting" )
    {
        forAll(gasProperties_, i)
        {
            gasProperties_.set
            (
                i,
                new gasHThermoPhysics
                (
                    dynamic_cast<const multiComponentMixture<gasHThermoPhysics>&>
                    (psiReactionThermo_).speciesData()[i]
                )
            );
        }
    }


}

// * * * * * * * * * * * * * * * * Destructors  * * * * * * * * * * * * * * //

flameletLindstedt::~flameletLindstedt()
{}

// * * * * * * * * * * * * *  Member Functions  * * * * * * * * * * * //

void flameletLindstedt::calculateFlamelet()
{

#   include "flameletLindstedtFields.H"

    solve
    (
        1.0/rho_ * fvm::ddt(cNp_)
      - fvm::laplacian(0.5 * Chi_*dimensionedScalar("one", dimLength*dimLength, 1.0)/rho_, cNp_)
      + fvc::laplacian(0.5 * Chi_*dimensionedScalar("one", dimLength*dimLength, 1.0)*cNp_/sqr(rho_), rho_)
      + (fvc::grad(cNp_/rho_) & fvc::grad(0.5 * Chi_*dimensionedScalar("one", dimLength*dimLength, 1.0)))
      ==
        R4 / rho_
      - R5 * pow(cNp_, 11.0/6.0) * pow(rhosFv_, 1.0/6.0) / rho_
      + fvm::Sp((1.0/sqr(rho_)) * fvc::ddt(rho_), cNp_)
      ,
        rho_.mesh().solver("flameletSoot")
    );


    Info << "Max Np " << max(cNp_) << endl;
    Info << "Min Np " << min(cNp_) << endl;

    cNp_.max(0.0);

    solve
    (
        1.0/rho_ * fvm::ddt(rhosFv_)
      - fvm::laplacian(0.5 * Chi_*dimensionedScalar("one", dimLength*dimLength, 1.0)/rho_, rhosFv_)
      + fvc::laplacian(0.5 * Chi_*dimensionedScalar("one", dimLength*dimLength, 1.0)*rhosFv_/sqr(rho_), rho_)
      + (fvc::grad(rhosFv_ / rho_) & fvc::grad(0.5 * Chi_*dimensionedScalar("one", dimLength*dimLength, 1.0)))
      ==
        R1 / rho_
      + R2 * pow(cNp_, 1.0/6.0) * pow(rhosFv_, 1.0/3.0) / rho_
      - (R3 + R6) * pow(cNp_, 1.0/3.0) * pow(rhosFv_, 2.0/3.0) / rho_
      + fvm::Sp((1.0/sqr(rho_)) * fvc::ddt(rho_), rhosFv_)
        ,
        rho_.mesh().solver("flameletSoot")
    );

    rhosFv_.max(0.0);

    soot_ = rhosFv_ /(rho_);
    nsoot_ = cNp_ * Na_;
    fv_ = rhosFv_ / rhos_;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
