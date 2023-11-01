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

#include "extendedDAdamoLFS.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(extendedDAdamoLFS, 0);

addToRunTimeSelectionTable
(
    laminarFlameSpeed,
    extendedDAdamoLFS,
    dictionary
);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

extendedDAdamoLFS::extendedDAdamoLFS
(
    const dictionary& dict,
    const volScalarField& Tu,
    const volScalarField& p,
    const volScalarField& Z  
)
:
    laminarFlameSpeed(dict, Tu, p, Z),

    coeffsDict_(dict.subDict(typeName + "Coeffs").subDict(fuel_)),
    
    leanExtension_(false),
    richExtension_(false)
{
    a_ = coeffsDict_.lookup<scalarList>("a");
    b_ = coeffsDict_.lookup<scalarList>("b");
    c_ = coeffsDict_.lookup<scalarList>("c");
    f_ = coeffsDict_.lookup<scalar>("f");
    
    uniformEqvr_ = false;
    uniformEqvrValue_ = 1.0;
    if(coeffsDict_.found("uniformEqvr"))
    {
        uniformEqvr_ = Switch(coeffsDict_.lookup("uniformEqvr"));
        uniformEqvrValue_ = readScalar(coeffsDict_.lookup("uniformEqvrValue"));
    }
    
    if(coeffsDict_.found("leanCoeffs"))
    {
        leanCoeffsDict_ = coeffsDict_.subDict("leanCoeffs");
        
        leanExtension_ = leanCoeffsDict_.lookup<Switch>("active");
        
        mlHigh_   = leanCoeffsDict_.lookup<scalarList>("mlHigh");
        mlMedium_ = leanCoeffsDict_.lookup<scalarList>("mlMedium");
        mlLow_    = leanCoeffsDict_.lookup<scalarList>("mlLow");
        qlHigh_   = leanCoeffsDict_.lookup<scalarList>("qlHigh");
        qlMedium_ = leanCoeffsDict_.lookup<scalarList>("qlMedium");
        qlLow_    = leanCoeffsDict_.lookup<scalarList>("qlLow");
        
        pWLean_    = leanCoeffsDict_.lookup<scalar>("pW");
        TWLean_    = leanCoeffsDict_.lookup<scalar>("TW");
        
        l_ = leanCoeffsDict_.lookup<scalarList>("l");
        m2_ = leanCoeffsDict_.lookup<scalar>("m2");
    }
    
    if(coeffsDict_.found("richCoeffs"))
    {
        richCoeffsDict_ = coeffsDict_.subDict("richCoeffs");
        
        leanExtension_ = richCoeffsDict_.lookup<Switch>("active");
        
        mrHigh_   = richCoeffsDict_.lookup<scalarList>("mrHigh");
        mrMedium_ = richCoeffsDict_.lookup<scalarList>("mrMedium");
        mrLow_    = richCoeffsDict_.lookup<scalarList>("mrLow");
        qrHigh_   = richCoeffsDict_.lookup<scalarList>("qrHigh");
        qrMedium_ = richCoeffsDict_.lookup<scalarList>("qrMedium");
        qrLow_    = richCoeffsDict_.lookup<scalarList>("qrLow");
        
        pWRich_    = richCoeffsDict_.lookup<scalar>("pW");
        TWRich_    = richCoeffsDict_.lookup<scalar>("TW");
        
        r_ = richCoeffsDict_.lookup<scalarList>("r");
        m1_ = richCoeffsDict_.lookup<scalar>("m1");
    }
    
    TRef_ = coeffsDict_.lookup<scalar>("TRef", 825.0);
    pRef_ = coeffsDict_.lookup<scalar>("pRef", 7e6);
    
    T0_ = coeffsDict_.lookup<scalar>("T0", 825.0);
    p0_ = coeffsDict_.lookup<scalar>("p0", 7e6);
    
    phiLimInf_ = coeffsDict_.lookupOrDefault<scalar>("phiLimInf", 0.7);
    phiLimSup_ = coeffsDict_.lookupOrDefault<scalar>("phiLimSup", 1.4);
    
    extremeLean_ = coeffsDict_.lookupOrDefault<scalar>("extremeLean", 0.4);
    extremeRich_ = coeffsDict_.lookupOrDefault<scalar>("extremeRich", 2.0);
    
    pRange_ = coeffsDict_.lookup<scalarList>("pRange");
    TRangeLow_ = coeffsDict_.lookup<scalarList>("TRangeLow");
    TRangeMedium_ = coeffsDict_.lookup<scalarList>("TRangeMedium");
    TRangeHigh_ = coeffsDict_.lookup<scalarList>("TRangeHigh");
    
    if
    (
        not(pRange_.size() == TRangeLow_.size()) or
        not(pRange_.size() == TRangeMedium_.size()) or
        not(pRange_.size() == TRangeHigh_.size()) or
        (pRange_.size() == 0)
    )
    {
        FatalErrorIn("extendedDAdamoLFS::extendedDAdamoLFS(const dictionary& dict, const volScalarField& Tu, const volScalarField& p, const volScalarField& Z)")
        << "lists 'pRange' 'TRangeLow' 'TRangeMedium' 'TRangeHigh' must be of same length and non-empty."
        << abort(FatalError);
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

extendedDAdamoLFS::~extendedDAdamoLFS()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

tmp<volScalarField> extendedDAdamoLFS::Su0pTphi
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


tmp<volScalarField> extendedDAdamoLFS::Su0pTphi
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
    
    label Su0Negative = 0;
    label outOfBound = 0;
    
    forAll(Su0, celli)
    {
        Su0[celli] = Su0pTphi(p[celli], Tu[celli], phi[celli], egr[celli]);
        
        if(Su0[celli] < 0.0)
        {
            Pout << "p[celli] = " << p[celli] << ", T[celli] = " << Tu[celli] << ", phi[celli] = " << phi[celli]
            <<  ", egr[celli] = " << egr[celli] << endl;
            
            Su0Negative++;
        }
        
        if ((phi[celli] < extremeLean_) or (phi[celli] > extremeRich_))
        {
            outOfBound++;
        }
    }
    
    reduce(Su0Negative, sumOp<label>());
    if(Su0Negative > 0)
    {
        Info << "Su0 is negative in " << Su0Negative << " cells!" << endl;
    }
    
    reduce(outOfBound, sumOp<label>());
    if ((outOfBound > 0) and showWarnings_)
    {
        WarningInFunction
        << "Computing laminar flame speed with equivalence ratio outside of validity boundaries in "
        << outOfBound << " cells. "
        << "phiRange: [" << extremeLean_ << ", " << extremeRich_ << "]" << nl
        << endl;
    }
    
    forAll(Su0.boundaryField(), patchi)
    {
        forAll(Su0.boundaryField()[patchi], facei)
        {
            Su0.boundaryFieldRef()[patchi][facei] =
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


tmp<volScalarField> extendedDAdamoLFS::operator()() const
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


tmp<volScalarField> extendedDAdamoLFS::deltaL() const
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


tmp<volScalarField> extendedDAdamoLFS::alphaStoich() const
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
