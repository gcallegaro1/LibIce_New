/*---------------------------------------------------------------------------*\

\*---------------------------------------------------------------------------*/

#include "cernikLaminarFlameSpeed.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(cernikLaminarFlameSpeed, 0);

addToRunTimeSelectionTable
(
    laminarFlameSpeed,
    cernikLaminarFlameSpeed,
    dictionary
);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

cernikLaminarFlameSpeed::cernikLaminarFlameSpeed
(
    const dictionary& dict,
    const volScalarField& Tu,
    const volScalarField& p,
    const volScalarField& Z  
)
:
    laminarFlameSpeed(dict, Tu, p, Z),
{}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

cernikLaminarFlameSpeed::~cernikLaminarFlameSpeed()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //


    //Calcolo velocita' laminare di fiamma condizioni ambiente SuRef


    //Calcolo velocita' laminare di fiamma corretta per condizioni reali Su0pTphi

inline scalar cernikLaminarFlameSpeed::Su0pTphi
(
    scalar p,
    scalar tunb,
    scalar phi,
    scalar Yres
) const
{

    scalar tunb2 = sqr(tunb);
    scalar phi2 = sqr(phi);
    scalar phi3 = phi*phi2;

    scalar c1 =
                (-6.906e-5 * tunb2+0.06875*tunb-25.13)*phi3
                +
                (1.155e-4*tunb2-0.11523*tunb+46.47)*phi2
                +
                (-4.185e-5*tunb2+0.04922*tunb-24.82)*phi
                +
                (6.57e-6*tunb2 - 9.55e-3*tunb+5.185);


    Info << "c1 = " << c1 << endl;

    scalar c2 = pow(1.0/(2.0*(phi)),-0.25);

    Info << "c2 = " << c2 << endl;

    Info << "c2 mul = " << pow(p, -c2) << ", p = " << p/1e5 << ", -c2 = " << -c2 << endl;



    scalar su = c1*pow(p/1e5, -c2);

    Info << "su = " << su << endl;

    scalar suRes = su * (1.0 - 1.5*Yres);

    Info << "suRes = " << suRes << endl;

    return suRes;

}


tmp<volScalarField> cernikLaminarFlameSpeed::Su0pTphi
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


tmp<volScalarField> cernikLaminarFlameSpeed::operator()() const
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
            Tu(),
            phi,
            egr
        );
    }
}

tmp<volScalarField> cernikLaminarFlameSpeed::deltaL() const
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


tmp<volScalarField> cernikLaminarFlameSpeed::alphaStoich() const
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
