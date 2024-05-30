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

#include "compositionLFS.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(compositionLFS, 0);

addToRunTimeSelectionTable
(
    laminarFlameSpeed,
    compositionLFS,
    dictionary
);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

compositionLFS::compositionLFS
(
    const dictionary& dict,
    const volScalarField& Tu,
    const volScalarField& p,
    const volScalarField& Z  
)
:
    laminarFlameSpeed(dict, Tu, p, Z),

    coeffsDict_(dict.subDict(typeName + "Coeffs").subDict(fuel_)),
    W_(dimensionedScalar(coeffsDict_.lookup("W")).value()),
    eta_(dimensionedScalar(coeffsDict_.lookup("eta")).value()),
    xi_(dimensionedScalar(coeffsDict_.lookup("xi")).value()),
    f_(dimensionedScalar(coeffsDict_.lookup("f")).value()),
    alpha_(dimensionedScalar(coeffsDict_.lookup("alpha")).value()),
    beta_(dimensionedScalar(coeffsDict_.lookup("beta")).value()),
    uniformEqvr_(false),
    uniformEqvrValue_(1.0)

{

    if(coeffsDict_.found("uniformEqvr"))
    {
        uniformEqvr_ = Switch(coeffsDict_.lookup("uniformEqvr"));
        uniformEqvrValue_ = readScalar(coeffsDict_.lookup("uniformEqvrValue"));
    }

}



// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

compositionLFS::~compositionLFS()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //



tmp<volScalarField> compositionLFS::Su0pTphi
(
    const volScalarField& p,
    const volScalarField& Tu,
    scalar phi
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
        Su0[celli] = Su0pTphi(p[celli], Tu[celli], phi, 0.0);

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
                    phi,
                    0.0
                );
        }
    }

    return tSu0;
}


tmp<volScalarField> compositionLFS::Su0pTphi
(
    const volScalarField& p,
    const volScalarField& Tu,
    const volScalarField& phi,
    const volScalarField& egr
) const
{

    //Info << "compositionLFS::Su0pTphi, max p = " << max(p).value() << ", min = " <<  min(p).value()  << endl;
    //Info << "compositionLFS::Su0pTphi, max Tu = " << max(Tu).value() << ", min = " <<  min(Tu).value()  << endl;
    //Info << "compositionLFS::Su0pTphi, max phi = " << max(phi).value() << ", min = " <<  min(phi).value()  << endl;
    //Info << "compositionLFS::Su0pTphi, max egr = " << max(egr).value() << ", min = " <<  min(egr).value()  << endl;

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

    label Su0Negative = 0;

    forAll(Su0, celli)
    {
        Su0[celli] = Su0pTphi(p[celli], Tu[celli], phi[celli], egr[celli]);

        if(Su0[celli] < 0.0)
        {
            //Pout << "p[celli] = " << p[celli] << ", T[celli] = " << Tu[celli] << ", phi[celli] = " << phi[celli]
            //<<  ", egr[celli] = " << egr[celli] << endl;

            Su0Negative++;
        }
    }

    reduce(Su0Negative, sumOp<label>());
    if(Su0Negative > 0)
    {
        Info << "Su0 is negative in " << Su0Negative << " cells!" << endl;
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


tmp<volScalarField> compositionLFS::operator()() const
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

tmp<volScalarField> compositionLFS::deltaL() const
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


tmp<volScalarField> compositionLFS::alphaStoich() const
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
