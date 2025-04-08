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

/*
#include "rhoPorousPimpleSolver.H"
#include "volFields.H"
#include "fvm.H"
#include "fvc.H"
#include "fvMatrices.H"
#include "addToRunTimeSelectionTable.H"
#include "debug.H"
*/
#include "rhoMRFPimpleSolver.H"
#include "parRun.H"

#include "Time.H"
#include "fvMesh.H"
#include "fvc.H"
#include "fvMatrices.H"
#include "fvm.H"
#include "linear.H"
#include "uniformDimensionedFields.H"
#include "calculatedFvPatchFields.H"
#include "extrapolatedCalculatedFvPatchFields.H"
#include "fixedValueFvPatchFields.H"
#include "zeroGradientFvPatchFields.H"
#include "fixedFluxPressureFvPatchScalarField.H"
#include "constrainHbyA.H"
#include "constrainPressure.H"
#include "adjustPhi.H"
#include "findRefCell.H"
#include "constants.H"

#include "psiThermo.H"
#include "OSspecific.H"
#include "argList.H"
#include "timeSelector.H"

#include "addToRunTimeSelectionTable.H"


// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(rhoMRFPimpleSolver, 0);
    addToRunTimeSelectionTable(coupledSolver, rhoMRFPimpleSolver, dictionary);
//    defineTypeNameAndDebug(lduMatrix, 0);
} // End namespace Foam


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::rhoMRFPimpleSolver::rhoMRFPimpleSolver
(
    int argc, 
    char *argv[],
    const dictionary& dict
)
:
    coupledSolver(argc,argv,dict),

    runTime_
    (
        Foam::Time::controlDictName,
        args().rootPath(),
        args().caseName()
    ),

    mesh_
    (
        IOobject
        (
            fvMesh::defaultRegion,
            runTime_.timeName(),
            runTime_,
            IOobject::MUST_READ
        )
    ),

    pimple_(mesh_),
    
    adjustTimeStep_(runTime_.controlDict().lookupOrDefault("adjustTimeStep", false)),

    maxCo_(runTime_.controlDict().lookupOrDefault<scalar>("maxCo", 1.0)),

    maxDeltaT_(runTime_.controlDict().lookupOrDefault<scalar>("maxDeltaT", GREAT)),

    fvOptions_(fv::options::New(mesh_)),
    
    pThermo_(fluidThermo::New(mesh_)),

    thermo_(pThermo_()),
    
    p_(thermo_.p()),
    
    rho_
    (
        IOobject
        (
            "rho",
            runTime_.timeName(),
            mesh_
        ),
        thermo_.rho()
    ),

    U_
    (
        IOobject
        (
            "U",
            runTime_.timeName(),
            mesh_,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_
    ),

    phi_
    (
        IOobject
        (
            "phi",
            runTime_.timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        linearInterpolate(rho_*U_) & mesh_.Sf()
    ),
    
    pressureControl_(p_, rho_, pimple_.dict(), false),

    turbulence_
    (
        compressible::turbulenceModel::New
        (
            rho_,
            U_,
            phi_,
            thermo_
        )
    ),

    dpdt_
    (
        fvc::DDt(surfaceScalarField("phiU", phi_/fvc::interpolate(rho_)),
        thermo_.p())
    ),

    K_("K", 0.5*magSqr(U_)),
    
    URel_
    (
        IOobject
        (
            "URel",
	        runTime_.timeName(),
	        mesh_,
	        IOobject::NO_READ,
	        IOobject::AUTO_WRITE
        ),
        U_
    ),

    T_1d_
    (
        IOobject
        (
            "T_1d",
            runTime_.timeName(),
            mesh_
        ),
        thermo_.T()
    ) //,

{
    Info << "Constructing the rhoMRFPimpleSolver \n" << endl;
    if(!isVerbose())
    {
        Foam::lduMatrix::debug = 0;
    }

    cumulativeContErr_ = 0.0;

    thermo_.validate(args().executable(), "h", "e");

    const volScalarField& psi = thermo_.psi();

    if (runTime_.controlDict().found("maxDeltaT"))
    (
        maxDeltaT_ = readScalar(runTime_.controlDict().lookup("maxDeltaT"))
    );
    
#   include "readTimeControlsRhoMRFPimple.H"
#   include "compressibleCourantNoRhoMRFPimple.H"
#   include "setInitialDeltaTRhoMRFPimple.H"
}



// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::rhoMRFPimpleSolver::evolve()
{       
        #include "createMRF_MRF.H"
        #include "readTimeControlsRhoMRFPimple.H"
        #include "compressibleCourantNoRhoMRFPimple.H"
        #include "setDeltaTRhoMRFPimple.H"

        runTime_++;

//      volScalarField& h = thermo_.h();
        const volScalarField& psi = thermo_.psi();

        if(isVerbose())
        {
            Info<< "Time = " << runTime_.timeName() << nl << endl;
        }

        if (pimple_.nCorrPIMPLE() <= 1)
        {
            solve(fvm::ddt(rho_) + fvc::div(phi_));
        }

        // --- Pressure-velocity PIMPLE corrector loop
        while (pimple_.loop())
        {
            #include "UEqnRhoMRFPimple.H"
            #include "hEqnRhoMRFPimple.H"

            // --- Pressure corrector loop
            while (pimple_.correct())
            {
                #include "pEqnRhoMRFPimple.H"
            }

            if (pimple_.turbCorr())
            {
                turbulence_->correct();
            }
        }

        runTime_.write();
}

void Foam::rhoMRFPimpleSolver::setTimeStep(Foam::scalar timeStep)
{
    runTime_.setDeltaT(timeStep);

    Foam::scalar endTime = runTime_.value() + timeStep;

    runTime_.setEndTime(endTime);
}

void Foam::rhoMRFPimpleSolver::setBoundaryValues
(
    word pname,
    scalar rhouin,
    scalar rhoin,
    scalar pin,
    scalar tin
)
{

    label idp = mesh_.boundaryMesh().findPatchID(pname);
/*
    volScalarField Cp_ = thermo_.Cp();
    volScalarField Rgas_ = 1/(thermo_.psi() * thermo_.T());
    volScalarField Cv_ = Cp_ - Rgas_;
    volScalarField gamma_ = Cp_/Cv_;
*/
    volScalarField Cp_ = thermo_.Cp();
    volScalarField Cv_ = thermo_.Cv();
    volScalarField Rgas_ = Cp_ - Cv_;
    volScalarField gamma_ = Cp_/Cv_;

    //surfaceScalarField& phid = phi_; //adt

    scalarField thisRho
    (
        thermo_.rho()().boundaryField()[idp].size(),
        0.0
    );

    vectorField thisU
    (
        U_.boundaryField()[idp].size(),
        vector::zero
    );

    scalarField thisE
    (
        thermo_.T().boundaryField()[idp].size(),
        0.0
    );

    scalarField thisK
    (
        turbulence_->k()().boundaryField()[idp].size(),
        0.0
    );

    scalarField thisEps
    (
        turbulence_->epsilon()().boundaryField()[idp].size(),
        0.0
    );
    
    scalarField thisP
    (
        thermo_.p().boundaryField()[idp].size(),
        0.0
    );

    scalarField thisT
    (
        T_1d_.boundaryField()[idp].size(),
        0.0
    );
/*
    scalarField thisPhi
    (
        phi_.boundaryField()[idp].size(),
        0.0
    ); */ //adt


    const fvPatch& thisFaces   = mesh_.boundary()[idp];
    const labelList& thisCells = thisFaces.faceCells();
    const vectorField normals  = thisFaces.nf();

    forAll(thisCells,faceI)
    {

        vector normal = normals[faceI];
        scalar gamma = gamma_[thisCells[faceI]];
        scalar R = Rgas_[thisCells[faceI]];
        scalar Cv = Cv_[thisCells[faceI]];

        vector rhoU = thermo_.rho()()[thisCells[faceI]] * U_[thisCells[faceI]];
        scalar rho  = thermo_.rho()()[thisCells[faceI]];
        scalar T    = thermo_.T()[thisCells[faceI]];
        vector U    = rhoU/rho;
        scalar p    = thermo_.p()[thisCells[faceI]];
        scalar e    = Cv*T + 0.5*magSqr(U);
        scalar h    = e + p/rho;

        vector rhoUN = rhouin * normal;
        scalar rhoN  = rhoin;
        vector UN    = rhoUN/rhoN;
        scalar pN    = pin;
        scalar TN    = tin;
        scalar eN    = Cv*TN + 0.5*magSqr(UN);
        scalar hN    = eN + pN/rhoN;

        scalar UOwnNorm =  U & normal;
        vector UOwnTang =  U - normal*UOwnNorm;

        scalar UNeiNorm = UN & normal;
        vector UNeiTang = UN - normal*UNeiNorm;

        scalar aOwn = Foam::sqrt ((gamma - 1)*(h  - 0.5*sqr(UOwnNorm)));
        scalar aNei = Foam::sqrt ((gamma - 1)*(hN - 0.5*sqr(UNeiNorm)));

        scalar sOwn = Foam::min(UOwnNorm - aOwn, UNeiNorm - aNei);
        scalar sNei = Foam::max(UNeiNorm + aNei, UOwnNorm + aOwn);

        scalar sStar = (
                           p - pN 
                         + rhoN*UNeiNorm*(sNei - UNeiNorm)
                         - rho*UOwnNorm*(sOwn - UOwnNorm)
                       )/
                       (
                           rhoN*(sNei - UNeiNorm)
                         - rho*(sOwn - UOwnNorm)
                       );

        scalar rhoOwnStar  = rho*(sOwn - UOwnNorm)/(sOwn - sStar);
        vector rhoUOwnStar = rho*(sStar * normal + UOwnTang)*(sOwn - UOwnNorm)/(sOwn - sStar);
        vector UOwnStar    =     (sStar * normal + UOwnTang)*(sOwn - UOwnNorm)/(sOwn - sStar);
        scalar rhoEOwnStar = rho*((sOwn - UOwnNorm)/(sOwn - sStar))*(e+(sStar - UOwnNorm)* 
                                      (
                                            sStar
                                         + (p / (rho * (sOwn - UOwnNorm)))
                                       ));


        scalar rhoNeiStar  = rhoN*(sNei - UNeiNorm)/(sNei - sStar);
        vector rhoUNeiStar = rhoN*(sStar * normal + UNeiTang)*(sNei - UNeiNorm)/(sNei - sStar);
        vector    UNeiStar =      (sStar * normal + UNeiTang)*(sNei - UNeiNorm)/(sNei - sStar);
        scalar rhoENeiStar = rhoN*((sNei - UNeiNorm)/(sNei - sStar))*(eN+(sStar - UNeiNorm)*(
                                       sStar
                                      +(pN/(rhoN*(sNei-UNeiNorm)))
                                    ));


        scalar rhoR;
        scalar ER;
        vector UR;

        if (sOwn >= 0)
        {
            rhoR = rho;
            UR   = U;
            ER   = e;
        }
        else if (sOwn < 0 && sStar >= 0)
        {
            rhoR = rhoOwnStar;
            UR   = UOwnStar;
            ER   = rhoEOwnStar/rhoOwnStar;
        }
        else  if(sStar < 0 && sNei > 0)
        {
            rhoR = rhoNeiStar;
            UR   = UNeiStar;
            ER   = rhoENeiStar/rhoNeiStar;
        }
        else 
        {
            rhoR = rhoN;
            UR   = UN;
            ER   = eN;
        }

        thisRho [faceI] = rhoR;
        thisU[faceI]    = UR;
        thisE[faceI]    = ER;
        //thisPhi[faceI]  = rhoR*(UR & thisFaces.Sf()[faceI]); //adt

        thisT[faceI]   = (ER - 0.5*magSqr(UR))/Cv;
        thisP[faceI]   = rhoR*R*(ER - 0.5*magSqr(UR))/Cv;

    }
    U_.boundaryField()[idp]== thisU;
    thermo_.p().boundaryFieldRef()[idp]== thisP;
    T_1d_.boundaryFieldRef()[idp]== thisT;
    //phid.boundaryField()[idp] == thisPhi; //adt

    thermo_.correct(); //adt: T non ancora aggiornata 
}


Foam::scalar Foam::rhoMRFPimpleSolver::getScalarBCValues
(
    const word& pname,
    const word& fieldName
) const
{
    scalar bcValue = 0.0;

    label pID = mesh_.boundaryMesh().findPatchID(pname);

    const fvPatch& pFaces = mesh_.boundary()[pID];
    const vectorField normals = pFaces.nf();

    bcValue = gAverage
    (
        mesh_.lookupObject<volScalarField>(fieldName).boundaryField().boundaryInternalField()[pID]
    );

    return bcValue;
    
}

Foam::scalar Foam::rhoMRFPimpleSolver::getVectorBCValues
(
    const word& pname,
    const word& fieldName
) const
{

    scalar bcValue = 0.0;

    label pID = mesh_.boundaryMesh().findPatchID(pname);

    const fvPatch& pFaces = mesh_.boundary()[pID];
    const vectorField normals = pFaces.nf();

    bcValue = gAverage
    (
        mesh_.lookupObject<volVectorField>(fieldName).boundaryField().boundaryInternalField()[pID] 
      & normals
    );

    return bcValue;
    
}

Foam::scalar Foam::rhoMRFPimpleSolver::dtMin
(
    const scalar cfl1D
) const
{
    scalar dtMin;

	if(pimple_.finalIter() > 1)
    {
        dtMin = 10;
    }
    else
    {
        dtMin = cfl1D*(1.0/max(mesh_.surfaceInterpolation::deltaCoeffs()).value())
            /(max(fvc::interpolate(mag(U_))).value() + SMALL);
    }
    return(dtMin);
}
// ************************************************************************* //
