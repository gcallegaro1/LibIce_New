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
    flameletNSC

DESCRIPTION

AUTHOR


*/
// ------------------------------------------------------------------------- //

#include "flameletNSC.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "specie.H"

namespace Foam
{
    defineTypeNameAndDebug(flameletNSC, 0);
    addToRunTimeSelectionTable(flameletSootModel, flameletNSC, dictionary);


// * * * * * * * * * * * * * * * * Static Data Members  * * * * * * * * * * * * * * //

    scalar flameletNSC::mwC_ = 12.011;
    scalar flameletNSC::mwO2_ = 31.998;



// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

flameletNSC::flameletNSC
(
    const dictionary& dict,
    const psiReactionThermo& ct,
    const volScalarField& rho,
    const volScalarField& Chi
)
:
    flameletSootModel(dict, ct, rho, Chi),

    coeffsDict_(dict.subDict(typeName + "Coeffs")),
    Af_(readScalar(coeffsDict_.lookup("Af"))),
    Tsf_((readScalar(coeffsDict_.lookup("Tsf")))),
    Coxi_((readScalar(coeffsDict_.lookup("Coxi")))),
    kA_a_((readScalar(coeffsDict_.lookup("kA_a")))),
    kA_Ea_((readScalar(coeffsDict_.lookup("kA_Ea")))),
    kB_a_((readScalar(coeffsDict_.lookup("kB_a")))),
    kB_Ea_((readScalar(coeffsDict_.lookup("kB_Ea")))),
    kT_a_((readScalar(coeffsDict_.lookup("kT_a")))),
    kT_Ea_((readScalar(coeffsDict_.lookup("kT_Ea")))),
    kZ_a_((readScalar(coeffsDict_.lookup("kZ_a")))),
    kZ_Ea_((readScalar(coeffsDict_.lookup("kZ_Ea")))),
    rhos_((readScalar(coeffsDict_.lookup("rhos")))),
    Ds_((readScalar(coeffsDict_.lookup("Ds")))),
    precursor_(coeffsDict_.lookup("precursor")),
    tFormLow_(-GREAT),
    tFormHigh_(GREAT),
    tOxiLow_(-GREAT)
{
    if(coeffsDict_.found("tFormLow"))
    {
        tFormLow_ = readScalar(coeffsDict_.lookup("tFormLow"));
    }
    if(coeffsDict_.found("tFormHigh"))
    {
        tFormHigh_ = readScalar(coeffsDict_.lookup("tFormHigh"));
    }
    if(coeffsDict_.found("tOxiLow"))
    {
        tOxiLow_ = readScalar(coeffsDict_.lookup("tOxiLow"));
    }

}

// * * * * * * * * * * * * * * * * Destructors  * * * * * * * * * * * * * * //

flameletNSC::~flameletNSC()
{}

// * * * * * * * * * * * * *  Member Functions  * * * * * * * * * * * //

tmp<volScalarField> flameletNSC::sootRateForm() const
{


    const volScalarField& yPrec = psiReactionThermo_.composition().Y(precursor_);
    const volScalarField& p = psiReactionThermo_.p();
    const volScalarField& T = psiReactionThermo_.T();



    tmp<volScalarField> tSootForm
    (
        new volScalarField
        (
            IOobject
            (
                "sootFormation",
                psiReactionThermo_.T().time().timeName(),
                psiReactionThermo_.T().db(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            psiReactionThermo_.T().mesh(),
            dimensionedScalar("zero", dimensionSet(1, -3, -1, 0, 0), 0.0),
            zeroGradientFvPatchScalarField::typeName
        )
    );

    forAll(T, celli)
    {
        if(T[celli] > tFormLow_ && T[celli] < tFormHigh_)
        {
//        tSootForm()[celli] = Af_ * yPrec[celli] * rho_[celli] * pow(p[celli]/1e5,0.5) * exp(Tsf_/T[celli]);
            tSootForm()[celli] = Af_ * max(yPrec[celli],SMALL) * rho_[celli] * pow(p[celli],0.5) * exp(Tsf_/T[celli]);
        }
    }

    return tSootForm;

}

tmp<volScalarField> flameletNSC::sootRateDestr() const
{

    const volScalarField& T = psiReactionThermo_.T();

    volScalarField cO2
    (
        IOobject
        (
            "cO2",
            rho_.time().timeName(),
            rho_.mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        rho_.mesh(),
        dimensionedScalar("zero", dimensionSet(1, -3, 0, 0, 0, 0, 0), 0)
    );

    if(psiReactionThermo_.composition().contains("O2"))
    {
        forAll(cO2, celli)
    {
            cO2[celli] = rho_[celli]*max(psiReactionThermo_.composition().Y("O2")[celli], SMALL)/mwO2_;
    }
    }
    if(psiReactionThermo_.composition().contains("ox"))
    {
        forAll(cO2, celli)
        {
            cO2[celli] = 0.233*rho_[celli]*max(psiReactionThermo_.composition().Y("ox")[celli],SMALL)/mwO2_;
    }
    }

    volScalarField pO2 = cO2*T*specie::RR/101325.0;

    scalarField kA = kA_a_*exp(kA_Ea_/T.internalField());
    scalarField kB = kB_a_*exp(kB_Ea_/T.internalField());
    scalarField kT = kT_a_*exp(kT_Ea_/T.internalField());
    scalarField kZ = kZ_a_*exp(kZ_Ea_/T.internalField());

    scalarField x = 1.0/(1.0+(kT/(kB*pO2)));

    scalarField Rtot = (kA*pO2/(1.0+kZ*pO2))*x + kB*pO2*(1.0-x);


    tmp<volScalarField> tSootDestr
    (
        new volScalarField
        (
            IOobject
            (
                "sootDestruction",
                psiReactionThermo_.T().time().timeName(),
                psiReactionThermo_.T().db(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            psiReactionThermo_.T().mesh(),
            dimensionedScalar("zero", dimensionSet(1, -3, -1, 0, 0), 0.0),
            zeroGradientFvPatchScalarField::typeName
        )
    );

    forAll(T, celli)
    {

        if(T[celli] > tOxiLow_ )
        {
//            tSootDestr()[celli] = Coxi_*60.0*mwC_/(rhos_*Ds_)*Rtot[celli]*rho_[celli];
            tSootDestr()[celli] = Coxi_*720.0/(rhos_*Ds_)*Rtot[celli]*rho_[celli];
        }
    }

    return tSootDestr;


}

void flameletNSC::calculateFlamelet()
{

    solve
    (
        fvm::ddt(soot_)
      - fvm::laplacian(0.5 * Chi_*dimensionedScalar("one", dimLength*dimLength, 1.0), soot_)
      + (fvc::grad(soot_) & fvc::grad(0.5 * Chi_*dimensionedScalar("one", dimLength*dimLength, 1.0)))
      ==
        sootRateForm()-
        (sootRateDestr()*soot_)
    );

}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
