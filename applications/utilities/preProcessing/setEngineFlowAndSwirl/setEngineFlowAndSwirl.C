/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 1991-2005 OpenCFD Ltd.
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

Application
    dieselFoam

Description
    Diesel engine spray and combustion code.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "engineTime.H"
#include "engineTopoChangerMesh.H"
#include "Switch.H"
#include "OFstream.H"
#include "wallFvPatch.H"
#include "bound.H"
#include "processorPolyPatch.H"
#include "timeSelector.H"
#include "pimpleControl.H"
#include "crankConRod.H"

#include "momentumTransportModel.H"
#include "fluidThermophysicalTransportModel.H"
#include "psiReactionThermophysicalTransportModel.H"
#include "psiReactionThermo.H"
#include "SLGThermo.H"
#include "thermoPhysicsTypes.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{

    argList::addBoolOption("noTurb", "do not initialize turbulent fields");

#   include "setRootCase.H"
#   include "createEngineTime.H"
#   include "createEngineDynamicMesh.H"

#   include "createFields.H"

    scalar Vphi = (constant::mathematical::pi*swirlRPMRatio*rpm/30).value();
    scalar b1 = j1(swirlProfile).value();
    scalar b2 = 2.0*b1/swirlProfile.value() - j0(swirlProfile).value();

    scalar omega = 0.125*(Vphi*bore*swirlProfile/b2).value();

    scalar cylinderRadius = 0.5*bore.value();

    scalar Umax = 0.0;
    forAll(mesh.C(), celli)
    {
        vector c = mesh.C()[celli] - swirlCenter;
        scalar r = ::pow(sqr(c & xT) + sqr(c & yT), 0.5);

        if (r <= cylinderRadius)
        {
            scalar b = j1(swirlProfile*r/cylinderRadius).value();
            scalar vEff = omega*b;
            r = max(r, SMALL);
            U[celli] = ((vEff/r)*(c & yT))*xT + (-(vEff/r)*(c & xT))*yT;
            Umax = max(Umax, mag(U[celli]));
        }
    }

    Info<< "Umax = " << Umax << endl;

    Info << "Setting axial velocity" << endl;

    label pistonPatchID = mesh.boundaryMesh().findPatchID("piston");
    label linerPatchID = mesh.boundaryMesh().findPatchID("liner");

    scalar maxZPiston = -GREAT;
    maxZPiston = max(mesh.boundary()[pistonPatchID].patch().localPoints()).z();
    reduce(maxZPiston, maxOp<scalar>());

    scalar maxZLiner = -GREAT;
    maxZLiner = max(mesh.boundary()[linerPatchID].patch().localPoints()).z();
    reduce(maxZLiner, maxOp<scalar>());

    scalar pistonVel = runTime.pistonSpeed().value();

    if(initUz)
    {

        forAll(mesh.C(), celli)
        {
            scalar Uz = 0.0;

            scalar curZ = mesh.C()[celli].z();

            if
            (
                curZ < maxZLiner
                &&
                curZ >= maxZPiston
            )
            {
                Uz = (1.0-(curZ - maxZPiston)/(maxZLiner - maxZPiston)) * pistonVel;
            }

            if(curZ <= maxZPiston)
            {
                Uz = pistonVel;
            }

            U[celli] += vector(0, 0, Uz);

        }
    }

    Switch zeroVelInCrevices(false);
    scalar boreFraction = GREAT;
    if(engineGeometry.found("zeroVelInCrevices"))
    {
       zeroVelInCrevices = Switch(engineGeometry.lookup("zeroVelInCrevices"));
       boreFraction = readScalar(engineGeometry.lookup("boreFraction"));
    }

    if(zeroVelInCrevices)
    {
        forAll(mesh.C(), celli)
        {
            scalar Uz = 0.0;

            scalar curZ = mesh.C()[celli].z();
            scalar curR = ::sqrt
            (
                ::sqr(mesh.C()[celli].x())
                +
                ::sqr(mesh.C()[celli].y())
            );

            if
            (
                curZ <= maxZPiston
                &&
                curR > 0.5 * boreFraction * bore.value()
            )
            {
                Uz = pistonVel;
                U[celli] = vector(0, 0, 0);
            }

        }
    }

    if(args.optionFound("noTurb"))
    {
        U.correctBoundaryConditions();
        U.write();
        return 0;
    }

/*
    volScalarField k
    (
        IOobject
        (
            "k",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    );
    volScalarField epsilon
    (
        IOobject
        (
            "epsilon",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    );
*/

    volScalarField& k = const_cast<volScalarField&>
            (mesh.lookupObject<volScalarField>("k"));


    volScalarField epsilonTurb
    (
        IOobject
        (
            "epsilon",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    );


    scalar uMeanP = 2.0 * stroke.value() * rpm.value() / 60.0;
    scalar up = Cup * uMeanP;
    scalar kMean = 1.5 * ::sqr(up);

    scalar Cmu75 = ::pow(0.09, .75);
    scalar epsMean = Cmu75 * ::pow(kMean, 1.5)/(CL * bore.value());

    Info << "initializing in-cylinder turbulence with: u' = " << up << " m/s; Li = " << CL * bore.value() << " m" << endl;
    Info << "initializing in-cylinder turbulence with: k = " << kMean << " m2/s2; epsilon = " << epsMean << " m2/s3" << endl;

    forAll(k, celli)
    {
        k[celli] = kMean;
        epsilonTurb[celli] = epsMean;
    }

    //k.correctBoundaryConditions();
    //epsilon.correctBoundaryConditions();
    U.correctBoundaryConditions();



    k.write();
    epsilonTurb.write();
    U.write();

    volScalarField omegaTurb
    (
        IOobject
        (
            "omega",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    );

    forAll(omegaTurb, celli)
    {
        omegaTurb[celli] = epsilonTurb[celli]/(0.09*k[celli]);
    }

    omegaTurb.write();

    Info<< "End\n" << endl;

    return(0);
}


// ************************************************************************* //
