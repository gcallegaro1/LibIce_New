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
    NagleStricklandConstable

DESCRIPTION

AUTHOR


*/
// ------------------------------------------------------------------------- //

#include "NagleStricklandConstable.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "specie.H"

namespace Foam
{
    defineTypeNameAndDebug(NagleStricklandConstable, 0);
    addToRunTimeSelectionTable(sootModel, NagleStricklandConstable, dictionary);


// * * * * * * * * * * * * * * * * Static Data Members  * * * * * * * * * * * * * * //

    scalar NagleStricklandConstable::mwC_ = 12.011;
    scalar NagleStricklandConstable::mwO2_ = 31.998;



// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

NagleStricklandConstable::NagleStricklandConstable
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

    consumeOxidizer_(coeffsDict_.lookup("consumeOxidizer")),
    consumePrecursor_(coeffsDict_.lookup("consumePrecursor")),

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

    wPrecursor_(coeffsDict_.lookup("wPrecursor")),
    carbonInPrecursor_(readScalar(coeffsDict_.lookup("carbonInPrecursor"))),
    useOutputSpecies_(coeffsDict_.lookup("useOutputSpecies")),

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

NagleStricklandConstable::~NagleStricklandConstable()
{}

// * * * * * * * * * * * * *  Member Functions  * * * * * * * * * * * //

tmp<volScalarField> NagleStricklandConstable::sootRateForm() const
{

    volScalarField yPrec
    (
        IOobject
        (
            "yPrec",
            psiReactionThermo_.T().time().timeName(),
            psiReactionThermo_.T().db(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        psiReactionThermo_.T().mesh(),
        dimensionedScalar("massFrac", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );


    if(!useOutputSpecies_)
    {

        const volScalarField& Yprecursor =
        const_cast<const volScalarField&>
        (
            rho_.mesh().lookupObject<volScalarField>(precursor_)
        );

        forAll(yPrec, celli)
        {
            yPrec[celli] = Yprecursor[celli];
        }

    }
    else
    {
        if(rho_.mesh().foundObject<volScalarField>("output-"+precursor_))
        {

            const volScalarField& Yprecursor =
            const_cast<const volScalarField&>
            (
                rho_.mesh().lookupObject<volScalarField>("output-"+precursor_)
            );

            forAll(yPrec, celli)
            {
                yPrec[celli] = Yprecursor[celli];
            }

        }
        else
        {

            const volScalarField& Yprecursor =
            const_cast<const volScalarField&>
            (
                rho_.mesh().lookupObject<volScalarField>("Youtput"+precursor_)
            );

            forAll(yPrec, celli)
            {
                yPrec[celli] = Yprecursor[celli];
            }

        }
    }

    forAll(yPrec, celli)
    {
        yPrec[celli] = max(yPrec[celli]-consPrec_[celli], 0.0);
    }

    volScalarField::Boundary& byPrec = yPrec.boundaryFieldRef();

    forAll(yPrec.boundaryField(), patchi)
    {
        forAll(yPrec.boundaryField()[patchi], facei)
        {
            byPrec[patchi][facei] = max(yPrec.boundaryField()[patchi][facei], 0.0);
        }
    }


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

    volScalarField& sootForm = tSootForm.ref();

    forAll(T, celli)
    {
        if(T[celli] > tFormLow_ && T[celli] < tFormHigh_)
        {
            sootForm[celli] = Af_ * max(yPrec[celli],SMALL) * rho_[celli] * pow(p[celli],0.5) * exp(Tsf_/T[celli]);
        }
    }

    return tSootForm;

}

tmp<volScalarField> NagleStricklandConstable::sootRateDestr() const
{

    Pout << "::sootRateDestr" << endl;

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


    if(!useOutputSpecies_)
    {
        if(psiReactionThermo_.composition().contains("O2"))
        {
            forAll(cO2, celli)
            {
                cO2[celli] = rho_[celli]*max(psiReactionThermo_.composition().Y("O2")[celli]-consO2_[celli], SMALL)/mwO2_;
            }
        }
    }
    else
    {

        if(rho_.mesh().foundObject<volScalarField>("output-O2"))
        {

            Info << "output species" << endl;

            const volScalarField& YoutputO2 =
            const_cast<const volScalarField&>
            (
                rho_.mesh().lookupObject<volScalarField>("output-O2")
            );

            volScalarField cO2 = psiReactionThermo_.rho()*(YoutputO2-consO2_)/mwO2_;
        }

        if(rho_.mesh().foundObject<volScalarField>("YoutputO2"))
        {
            
            Info << "output species" << endl;
            
            const volScalarField& YoutputO2 =
            const_cast<const volScalarField&>
            (
                rho_.mesh().lookupObject<volScalarField>("YoutputO2")
            );

            volScalarField cO2 = psiReactionThermo_.rho()*(YoutputO2-consO2_)/mwO2_;

        }
    }

    volScalarField pO2 = cO2*T*constant::thermodynamic::RR/101325.0;
    pO2.max(SMALL);

    const scalarField& ifT = T.internalField();

    scalarField kA = kA_a_*exp(kA_Ea_/ifT);
    scalarField kB = kB_a_*exp(kB_Ea_/ifT);
    scalarField kT = kT_a_*exp(kT_Ea_/ifT);
    scalarField kZ = kZ_a_*exp(kZ_Ea_/ifT);

    Pout << "pre x" << endl; 

    scalarField x = 1.0/(1.0+(kT/(kB*pO2)));

    Pout << "Rtot pre" << endl;
    scalarField Rtot = (kA*pO2/(1.0+kZ*pO2))*x + kB*pO2*(1.0-x);
    Pout << "Rtot post" << endl;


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

    volScalarField& sootDestr = tSootDestr.ref();

    forAll(T, celli)
    {
        if(T[celli] > tOxiLow_ )
        {
            sootDestr[celli] = Coxi_*72.0/(rhos_*Ds_)*Rtot[celli]*rho_[celli];
        }
    }

    return tSootDestr;


}

void NagleStricklandConstable::calculate()
{

    solve
    (
        fvm::ddt(rho_, soot_)
      + fvm::div(phi_, soot_)
      - fvm::laplacian((psiReactionThermo_.mu()+ turbulence_.muEff()/Sct_), soot_, "laplacian(muEff,soot)")
      ==
        sootRateForm()-
        (sootRateDestr()*soot_)
        ,
        "Yi"
    );

    if(consumeOxidizer_)
    {

        solve
        (
            fvm::ddt(rho_, consO2_)
          + fvm::div(phi_, consO2_)
          - fvm::laplacian(psiReactionThermo_.mu()+ turbulence_.mut()/Sct_, consO2_)
          ==
            sootRateDestr()*soot_*mwO2_/mwC_
            ,
            "Yi"
        );

    }

    if(consumePrecursor_)
    {
        solve
        (
            fvm::ddt(rho_, consPrec_)
          + fvm::div(phi_, consPrec_)
          - fvm::laplacian(psiReactionThermo_.mu()+ turbulence_.mut()/Sct_, consPrec_)
          ==
             sootRateForm() * wPrecursor_ * carbonInPrecursor_/(dimensionedScalar("molW", wPrecursor_.dimensions(), mwC_))
            ,
            "Yi"
        );
    }

    fv_ = rho_ * soot_ / dimensionedScalar("rhos", dimDensity, rhos_);
    
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
