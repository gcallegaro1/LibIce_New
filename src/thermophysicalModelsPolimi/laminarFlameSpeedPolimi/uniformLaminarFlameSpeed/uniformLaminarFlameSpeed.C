/*---------------------------------------------------------------------------*\

\*---------------------------------------------------------------------------*/

#include "uniformLaminarFlameSpeed.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(uniformLaminarFlameSpeed, 0);

addToRunTimeSelectionTable
(
    laminarFlameSpeed,
    uniformLaminarFlameSpeed,
    dictionary
);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

uniformLaminarFlameSpeed::uniformLaminarFlameSpeed
(
    const dictionary& dict,
    const volScalarField& Tu,
    const volScalarField& p,
    const volScalarField& Z  
)
:
    laminarFlameSpeed(dict, Tu, p, Z),

    coeffsDict_(dict.subDict(typeName + "Coeffs")),

    Su0_(readScalar(coeffsDict_.lookup("Su0")))
{}

uniformLaminarFlameSpeed::uniformLaminarFlameSpeed
(
    const dictionary& dict,
    const psiReactionThermo& ct,
    const volScalarField& Tu
)
:
    laminarFlameSpeed(dict, ct, Tu),

    coeffsDict_(dict.subDict(typeName + "Coeffs")),

    Su0_(readScalar(coeffsDict_.lookup("Su0")))

{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

uniformLaminarFlameSpeed::~uniformLaminarFlameSpeed()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

inline scalar uniformLaminarFlameSpeed::SuRef
(
    scalar phi
) const
{

    return Su0_;

}



    //Calcolo velocita' laminare di fiamma corretta per condizioni reali Su0pTphi

inline scalar uniformLaminarFlameSpeed::Su0pTphi
(
    scalar p,
    scalar Tu,
    scalar phi,
    scalar Yres
) const
{

    return Su0_;

}


tmp<volScalarField> uniformLaminarFlameSpeed::Su0pTphi
(
    const volScalarField& p,
    const volScalarField& Tu,
    const volScalarField& phi,
    const volScalarField& egr
) const
{
    tmp<volScalarField> tSu0
    (
        new volScalarField
        (
            IOobject
            (
                "Su0",
                p.time().timeName(),
                p.db(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            p.mesh(),
            dimensionedScalar("Su0", dimVelocity, 0.0)
        )
    );

    volScalarField& Su0 = tSu0.ref();

    forAll(Su0, celli)
    {
        Su0[celli] = Su0pTphi(p[celli], Tu[celli], phi[celli], egr[celli]);
    }

    volScalarField::Boundary& bSu0 =  Su0.boundaryFieldRef();

    forAll(Su0.boundaryField(), patchi)
    {
        forAll(Su0.boundaryField()[patchi], facei)
        {
            bSu0[patchi][facei] =
                Su0pTphi
                (
                    p.boundaryField()[patchi][facei],
                    Tu.boundaryField()[patchi][facei],
                    phi.boundaryField()[patchi][facei],
            egr.boundaryField()[patchi][facei]
                );
        }
    }

    return tSu0;
}


tmp<volScalarField> uniformLaminarFlameSpeed::operator()() const
{
    //- The laminar flame speed is calculated only using the actual equivalence ratio (Eqvr),
    //  because if we have EGR with O2 the Phi (equivalence ratio user-specified) changes.

    const volScalarField& phi =
        const_cast<volScalarField&>
        (psiReactionThermo_.p().mesh().lookupObject<volScalarField>("Eqvr"));

    const volScalarField& egr =
        const_cast<volScalarField&>
        (psiReactionThermo_.p().mesh().lookupObject<volScalarField>("actualEGR"));

    scalar maxPhi = max(phi).value();
    scalar minPhi = min(phi).value();
    reduce(maxPhi, maxOp<scalar>());
    reduce(minPhi, minOp<scalar>());
    Info << "max Phi = " << maxPhi << ", min Phi = " << minPhi << endl;

    scalar maxEgr = max(egr).value();
    scalar minEgr = min(egr).value();
    reduce(maxEgr, maxOp<scalar>());
    reduce(minEgr, minOp<scalar>());
    Info << "max EGR = " << maxEgr*100 << " %" << ", min EGR = " << minEgr*100 << " %" << endl;

    {
        return Su0pTphi
        (
            psiReactionThermo_.p(),
            Tu(),
            phi,
            egr
        );
    }
}


tmp<volScalarField> uniformLaminarFlameSpeed::deltaL() const
{

    tmp<volScalarField> tDeltaL
    (
        new volScalarField
        (
            IOobject
            (
                "DeltaL",
                psiReactionThermo_.p().time().timeName(),
                psiReactionThermo_.p().db(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            psiReactionThermo_.p().mesh(),
            dimensionedScalar("DeltaL", dimLength, 0.0)
        )
    );

    return tDeltaL;
}


tmp<volScalarField> uniformLaminarFlameSpeed::alphaStoich() const
{

    tmp<volScalarField> tAlphaStoich
    (
        new volScalarField
        (
            IOobject
            (
                "alphaStoich",
                psiReactionThermo_.p().time().timeName(),
                psiReactionThermo_.p().db(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            psiReactionThermo_.p().mesh(),
            dimensionedScalar("alphaStoich", dimless, 0.0)
        )
    );


    return tAlphaStoich;
}



// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
