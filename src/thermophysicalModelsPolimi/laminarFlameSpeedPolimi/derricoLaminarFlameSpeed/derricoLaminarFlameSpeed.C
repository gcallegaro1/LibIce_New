/*---------------------------------------------------------------------------*\

\*---------------------------------------------------------------------------*/

#include "derricoLaminarFlameSpeed.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(derricoLaminarFlameSpeed, 0);

addToRunTimeSelectionTable
(
    laminarFlameSpeed,
    derricoLaminarFlameSpeed,
    dictionary
);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

derricoLaminarFlameSpeed::derricoLaminarFlameSpeed
(
    const dictionary& dict,
    const volScalarField& Tu,
    const volScalarField& p,
    const volScalarField& Z  
)
:
    laminarFlameSpeed(dict, Tu, p, Z),

    coeffsDict_(dict.subDict(typeName + "Coeffs")),

    B0_(readScalar(coeffsDict_.lookup("B0"))),
    B1_(readScalar(coeffsDict_.lookup("B1"))),
    B2_(readScalar(coeffsDict_.lookup("B2"))),
    B3_(readScalar(coeffsDict_.lookup("B3"))),
    B4_(readScalar(coeffsDict_.lookup("B4"))),

    A0_(dimensionedScalar(coeffsDict_.lookup("A0")).value()),
    A1_(dimensionedScalar(coeffsDict_.lookup("A1")).value()),
    A2_(dimensionedScalar(coeffsDict_.lookup("A2")).value()),
    A3_(dimensionedScalar(coeffsDict_.lookup("A3")).value()),
    A4_(dimensionedScalar(coeffsDict_.lookup("A4")).value()),
    phi0_(dimensionedScalar(coeffsDict_.lookup("phi0")).value()),
    alpha_(dimensionedScalar(coeffsDict_.lookup("alpha")).value()),
    beta_(dimensionedScalar(coeffsDict_.lookup("beta")).value())
{}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

derricoLaminarFlameSpeed::~derricoLaminarFlameSpeed()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

inline scalar derricoLaminarFlameSpeed::SuRef
(
    scalar phi
) const
{

    scalar suRef = 0;

    if(phi < 1.3)
    {
        suRef = -202.596*pow(phi, 3.0)+429.547*pow(phi, 2.0)-220.228*(phi)+31.736;
    }
    else
    {
        suRef = 7883.2*pow(phi, 4.0)-47137*pow(phi, 3.0)+105669.0*pow(phi, 2.0)-105287*phi+39362.0;

    }

    suRef /= 100.0;

    return suRef;

}



    //Calcolo velocita' laminare di fiamma corretta per condizioni reali Su0pTphi

inline scalar derricoLaminarFlameSpeed::Su0pTphi
(
    scalar p,
    scalar Tu,
    scalar phi,
    scalar Yres
) const
{
    //Info << " phi = " << phi << endl;
    static const scalar Tref = 300.0;
    static const scalar pRef = 1.01e5;

    scalar corr = A0_*exp((Tu/Tref)*(A1_+A2_*pow((phi-phi0_),alpha_)))*pow((p/pRef),(A3_+A4_*pow((phi-phi0_),beta_)))*(1 - 1.5*Yres);

    return SuRef(phi)*corr;

}


tmp<volScalarField> derricoLaminarFlameSpeed::Su0pTphi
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


tmp<volScalarField> derricoLaminarFlameSpeed::operator()() const
{
    //- The laminar flame speed is calculated only using the actual equivalence ratio (Eqvr),
    //  because if we have EGR with O2 the Phi (equivalence ratio user-specified) changes.

    const volScalarField& phi =
        const_cast<volScalarField&>
        (p_.mesh().lookupObject<volScalarField>("Eqvr"));

    const volScalarField& egr =
        const_cast<volScalarField&>
        (p_.mesh().lookupObject<volScalarField>("actualEGR"));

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
            p_,
            Tu_,
            phi,
            egr
        );
    }
}


tmp<volScalarField> derricoLaminarFlameSpeed::deltaL() const
{

    tmp<volScalarField> tDeltaL
    (
        new volScalarField
        (
            IOobject
            (
                "DeltaL",
                p_.time().timeName(),
                p_.db(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            p_.mesh(),
            dimensionedScalar("DeltaL", dimLength, 0.0)
        )
    );


    return tDeltaL;
}


tmp<volScalarField> derricoLaminarFlameSpeed::alphaStoich() const
{

    tmp<volScalarField> tAlphaStoich
    (
        new volScalarField
        (
            IOobject
            (
                "alphaStoich",
                p_.time().timeName(),
                p_.db(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            p_.mesh(),
            dimensionedScalar("alphaStoich", dimless, 0.0)
        )
    );


    return tAlphaStoich;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
