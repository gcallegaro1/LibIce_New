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
#include "flameletLeungLindstedtJones.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "specie.H"
#include "multiComponentMixture.H"
#include "PtrList.H"
#include "mathematicalConstants.H"

namespace Foam
{
    defineTypeNameAndDebug(flameletLeungLindstedtJones, 0);
    addToRunTimeSelectionTable(flameletSootModel, flameletLeungLindstedtJones, dictionary);


// * * * * * * * * * * * * * * * * Static Data Members  * * * * * * * * * * * * * * //

    dimensionedScalar flameletLeungLindstedtJones::mwC_ = dimensionedScalar("mwC", dimensionSet(1, 0, 0, 0, -1, 0, 0), 12.011);
    dimensionedScalar flameletLeungLindstedtJones::mwO2_ = dimensionedScalar("mwO2", dimensionSet(1, 0, 0, 0, -1, 0, 0), 31.998);
    dimensionedScalar flameletLeungLindstedtJones::mwOH_ = dimensionedScalar("mwOH", dimensionSet(1, 0, 0, 0, -1, 0, 0), 17.007);
    dimensionedScalar flameletLeungLindstedtJones::Na_ = dimensionedScalar("Na", dimensionSet(0, 0, 0, 0, -1, 0, 0), 6.023e+26);
    dimensionedScalar flameletLeungLindstedtJones::RR_ = dimensionedScalar("RR", dimensionSet(1, 2, -2, -1, -1, 0, 0), 8314.472);


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

flameletLeungLindstedtJones::flameletLeungLindstedtJones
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

    aAlpha_(coeffsDict_.lookupOrDefault("aAlpha", dimensionedScalar("aAlpha", dimless/dimTime, 1.0e4))), 
    TaAlpha_(coeffsDict_.lookupOrDefault("TaAlpha", dimensionedScalar("TaAlpha", dimTemperature, 21100))), 
    lAlpha_(coeffsDict_.lookupOrDefault("lAlpha", dimensionedScalar("lAlpha", dimless, 1.0))),

    rhos_(coeffsDict_.lookupOrDefault("rhos", dimensionedScalar("rhos",dimMass/dimVol, 2000))),
    
    mBeta_(coeffsDict_.lookupOrDefault("mBeta", dimensionedScalar("mBeta", dimless, 1))), 
    TaBeta_(coeffsDict_.lookupOrDefault("TaBeta", dimensionedScalar("TaBeta", dimTemperature, 12100))),
    nBeta_(coeffsDict_.lookupOrDefault("nBeta", dimensionedScalar("nBeta", dimless, 0.5))), 
    Cbeta_(coeffsDict_.lookupOrDefault("nBeta", dimensionedScalar("Cbeta", dimless, 6.0))), 
    Mp_(coeffsDict_.lookupOrDefault("Mp", dimensionedScalar("Mp", dimMass/dimMoles, 12.00))),        
    bBeta_(coeffsDict_.lookupOrDefault("bBeta", dimensionedScalar("bBeta",dimensionSet(0, 0.5, -1, 0, 0, 0, 0), 9.0e3))),

    Cmin_(coeffsDict_.lookupOrDefault("Cmin", dimensionedScalar("Cmin", dimless, 100))), 

//    cGamma_(coeffsDict_.lookupOrDefault("cGamma", dimensionedScalar("cGamma",dimensionSet(0, -1, 1, 0.5, 0, 0, 0), 1.27e-2))),
//    Gamma_(coeffsDict_.lookupOrDefault("Gamma", dimensionedScalar("Gamma",dimensionSet(0, 0, 0, 0, 0, 0, 0),  0.1))),

    Coxi_(coeffsDict_.lookupOrDefault("Coxi", dimensionedScalar("Coxi",dimensionSet(0, 1, -1, 0, 0, 0, 0), 2.00))),
    Comega_(coeffsDict_.lookupOrDefault("Comega", dimensionedScalar("Comega",dimensionSet(1, 1, -1, -0.5, -1, 0, 0), 105.8125))),
    etaColl_(coeffsDict_.lookupOrDefault("etaColl", dimensionedScalar("etaColl",dimensionSet(0, 0, 0, 0, 0, 0, 0), 0.014))), 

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

    c6Ox_(coeffsDict_.lookupOrDefault("c6Ox", dimensionedScalar("c6Ox",dimensionSet(0, 1, -1, 0, 0, 0, 0),0 ))), 
    TaOx_(coeffsDict_.lookupOrDefault("TaOx", dimensionedScalar("TaOx",dimensionSet(0, 0, 0, 1, 0, 0, 0), 19680))),  

    T_(psiReactionThermo_.T()),


        
    precursor_(coeffsDict_.lookup("precursor")),

    sootOxModel_(coeffsDict_.lookup("sootOxModel")),

    gasProperties_(psiReactionThermo_.composition().Y().size()),
    
    includePrecursorConsumption_(coeffsDict_.lookupOrDefault("includePrecursorConsumption", false)),

    consumedPrecursor_
    (
        IOobject
        (
            "consumedPrecursor",
            rho_.time().timeName(),
            rho_.mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        soot_
    ),
    
    carbonAtomsInPrecursor_(0),
    
    includeO2Oxidation_(coeffsDict_.lookupOrDefault("includeO2Oxidation",true))
{

    if(includePrecursorConsumption_)
    {
        carbonAtomsInPrecursor_ = readScalar(coeffsDict_.lookup("carbonAtomsInPrecursor"));
    }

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

flameletLeungLindstedtJones::~flameletLeungLindstedtJones()
{}

// * * * * * * * * * * * * *  Member Functions  * * * * * * * * * * * //

void flameletLeungLindstedtJones::calculateFlamelet()
{

#   include "flameletLeungLindstedtJonesFields.H"

    if(includePrecursorConsumption_)
    {
    
        volScalarField consumedPrecursorRate = -carbonAtomsInPrecursor_ * (nucleationForRhosFv+surfGrowth)/ rho_ * mwPrecursor / Mp_;
    
        solve
        (
            fvm::ddt(consumedPrecursor_)
          - fvm::laplacian(0.5 * Chi_*dimensionedScalar("one", dimLength*dimLength, 1.0), consumedPrecursor_)
          + (fvc::grad(consumedPrecursor_) & fvc::grad(0.5 * Chi_*dimensionedScalar("one", dimLength*dimLength, 1.0)))
          ==
            consumedPrecursorRate,
            rho_.mesh().solver("flameletSoot")
        );

        Info << "min consumedPrecursor = " << min(consumedPrecursor_).value() << ", max consumedPrecursor = " << max(consumedPrecursor_).value() << endl;

    }

    cNpRR_ =  nucleation - fvc::Sp(coagulation * cNp_ , cNp_);   
    
    solve
    (
        1.0/rho_ * fvm::ddt(cNp_)
      - fvm::laplacian(0.5 * Chi_*dimensionedScalar("one", dimLength*dimLength, 1.0)/rho_, cNp_)
      + fvc::laplacian(0.5 * Chi_*dimensionedScalar("one", dimLength*dimLength, 1.0)*cNp_/sqr(rho_), rho_)

      + (fvc::grad(cNp_/rho_) & fvc::grad(0.5 * Chi_*dimensionedScalar("one", dimLength*dimLength, 1.0)))
      ==
        nucleation/rho_
      - fvm::Sp(coagulation * cNp_/rho_ , cNp_)
      + fvm::Sp((1.0/sqr(rho_)) * fvc::ddt(rho_), cNp_)
        ,
        rho_.mesh().solver("flameletSoot")
    );

    Info << "Max Np " << max(cNp_) << endl;
    Info << "Min Np " << min(cNp_) << endl;

    cNp_.max(0.0);

    Info << "pre eq rhosFv_" << endl;

    rhosFvRR_ =  nucleationForRhosFv + surfGrowth - fvDestr - fvDestrO2;   

    solve
    (
        1.0/rho_ * fvm::ddt(rhosFv_)
      - fvm::laplacian(0.5 * Chi_*dimensionedScalar("one", dimLength*dimLength, 1.0)/rho_, rhosFv_)
      + fvc::laplacian(0.5 * Chi_*dimensionedScalar("one", dimLength*dimLength, 1.0)*rhosFv_/sqr(rho_), rho_)
      + (fvc::grad(rhosFv_ / rho_) & fvc::grad(0.5 * Chi_*dimensionedScalar("one", dimLength*dimLength, 1.0)))
      ==
        nucleationForRhosFv / rho_
      + surfGrowth / rho_
      - fvDestr / rho_
      - fvDestrO2 / rho_      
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
