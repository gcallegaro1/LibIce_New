/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM; if not, write to the Free Software Foundation,
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

\*---------------------------------------------------------------------------*/

#include "MetghalchiKeck.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(MetghalchiKeck, 0);

addToRunTimeSelectionTable
(
    laminarFlameSpeed,
    MetghalchiKeck,
    dictionary
);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

MetghalchiKeck::MetghalchiKeck
(
    const dictionary& dict,
    const volScalarField& Tu,
    const volScalarField& p,
    const volScalarField& Z  
)
:
    laminarFlameSpeed(dict, Tu, p, Z),

    coeffsDict_(dict.subDict(typeName + "Coeffs").subDict(fuel_)),
    Xegr_(dimensionedScalar(coeffsDict_.lookup("Xegr")).value()),
    fim_(dimensionedScalar(coeffsDict_.lookup("fim")).value()),
    Bfi_(dimensionedScalar(coeffsDict_.lookup("Bfi")).value()),
    Bm_(dimensionedScalar(coeffsDict_.lookup("Bm")).value())
{}



// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

MetghalchiKeck::~MetghalchiKeck()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

inline scalar MetghalchiKeck::SuRef
(
    scalar phi
) const
{
    if (phi > SMALL)
    {
        //return W_*pow(phi, eta_)*exp(-xi_*sqr(phi - 1.075));
        return Bm_+Bfi_*sqr(phi-fim_);
    }
    else
    {
        return 0.0;
    }
}


inline scalar MetghalchiKeck::Su0pTphi
(
    scalar p,
    scalar Tu,
    scalar phi,
    scalar Yres
) const
{
    static const scalar Tref = 298.0;
    static const scalar pRef = 1.0e5;

    scalar alpha=2.18-0.8*(phi-scalar(1));
    scalar beta=-0.16+0.22*(phi-scalar(1));

    return SuRef(phi)*pow((Tu/Tref), alpha)*pow((p/pRef), beta)*(1 - Xegr_*Yres);
}

tmp<volScalarField> MetghalchiKeck::Su0pTphiXegr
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
//        Su0[celli] = Su0pTphi(p[celli], Tu[celli], phi[celli], Xegr_);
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

tmp<volScalarField> MetghalchiKeck::operator()() const
{
    //- The laminar flame speed is calculated only using the actual equivalence ratio (Eqvr),
    //  because if we have EGR with O2 the Phi (equivalence ratio user-specified) changes.

    volScalarField& phi =
        const_cast<volScalarField&>
        (p_.mesh().lookupObject<volScalarField>("Eqvr"));

    volScalarField& egr =
        const_cast<volScalarField&>
        (p_.mesh().lookupObject<volScalarField>("actualEGR"));

    forAll(phi, celli)
    {
        if(phi[celli] < 0.2)
        {
            phi[celli] = 0.2;
        }
        if(phi[celli] > 2)
        {
            phi[celli] = 2;
        }

        if(egr[celli] < SMALL)
        {
            egr[celli] = 0;
        }
        if(egr[celli] > .5)
        {
            egr[celli] = .5;
        }
    }

    volScalarField::Boundary& bphi =  phi.boundaryFieldRef();
    volScalarField::Boundary& begr =  egr.boundaryFieldRef();

    forAll(phi.boundaryField(), patchi)
    {
        forAll(phi.boundaryField()[patchi], facei)
        {
            if(phi.boundaryField()[patchi][facei] < 0.2)
            {
                bphi[patchi][facei] = 0.2;
            }
            if(phi.boundaryField()[patchi][facei] > 2)
            {
                bphi[patchi][facei] = 2;
            }

            if(egr.boundaryField()[patchi][facei] < SMALL)
            {
                begr[patchi][facei] = 0;
            }
            if(egr.boundaryField()[patchi][facei] > .5)
            {
                begr[patchi][facei] = .5;
            }
        }
    }

    phi.correctBoundaryConditions();
    egr.correctBoundaryConditions();

    scalar maxEgr = max(egr).value();
    scalar minEgr = min(egr).value();
    reduce(maxEgr, maxOp<scalar>());
    reduce(minEgr, minOp<scalar>());
    Info << "max EGR = " << maxEgr*100 << " %" << ", min EGR = " << minEgr*100 << " %" << endl;

    return Su0pTphiXegr
    (
        p_,
        Tu_,
        phi,
        egr
    );
}



tmp<volScalarField> MetghalchiKeck::deltaL() const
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



tmp<volScalarField> MetghalchiKeck::alphaStoich() const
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
