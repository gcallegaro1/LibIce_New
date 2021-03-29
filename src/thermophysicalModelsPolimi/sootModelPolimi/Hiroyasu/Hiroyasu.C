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
    Hiroyasu

DESCRIPTION

AUTHOR


*/
// ------------------------------------------------------------------------- //

#include "Hiroyasu.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "specie.H"

namespace Foam
{
    defineTypeNameAndDebug(Hiroyasu, 0);
    addToRunTimeSelectionTable(sootModel, Hiroyasu, dictionary);


// * * * * * * * * * * * * * * * * Static Data Members  * * * * * * * * * * * * * * //

    scalar Hiroyasu::mwC_ = 12.011;
    scalar Hiroyasu::mwO2_ = 31.998;



// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Hiroyasu::Hiroyasu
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


    coeffsDict_(dict.subDict(typeName + "Coeffs")),
    Af_(readScalar(coeffsDict_.lookup("Af"))),
    Tsf_((readScalar(coeffsDict_.lookup("Tsf")))),
    Ab_(readScalar(coeffsDict_.lookup("Ab"))),
    Tsb_((readScalar(coeffsDict_.lookup("Tsb")))),
    precursor_(coeffsDict_.lookup("precursor"))
{}

// * * * * * * * * * * * * * * * * Destructors  * * * * * * * * * * * * * * //

Hiroyasu::~Hiroyasu()
{}

// * * * * * * * * * * * * *  Member Functions  * * * * * * * * * * * //

tmp<volScalarField> Hiroyasu::sootRateForm() const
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

    volScalarField sootForm = tSootForm.ref();

    forAll(T, celli)
    {
        sootForm[celli] = Af_ * yPrec[celli] * rho_[celli] * (p[celli]/1e5) * exp(Tsf_/T[celli]);
    }

    return tSootForm;

}

tmp<volScalarField> Hiroyasu::sootRateDestr() const
{

    const volScalarField& T = psiReactionThermo_.T();
    const volScalarField& p = psiReactionThermo_.p();

    volScalarField cO2 = psiReactionThermo_.rho()*psiReactionThermo_.composition().Y("O2")/mwO2_;
    volScalarField pO2 = cO2*T*constant::thermodynamic::RR;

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

    volScalarField sootDestr = tSootDestr.ref();

    forAll(T, celli)
    {
        sootDestr[celli] = rho_[celli] * Ab_ * (pO2[celli]/0.021e6) * exp(Tsb_/T[celli]);
    }

    return tSootDestr;


}

void Hiroyasu::calculate()
{

    solve
    (
        fvm::ddt(rho_, soot_)
      + fvm::div(phi_, soot_)
      - fvm::laplacian((psiReactionThermo_.mu()+ turbulence_.muEff()/Sct_), soot_, "laplacian(muEff,soot)")
      ==
        sootRateForm()-
        (sootRateDestr()*soot_)
    );

}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
