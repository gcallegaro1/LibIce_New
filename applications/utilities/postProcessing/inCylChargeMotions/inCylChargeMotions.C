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

Application
    dieselFoam

Description
    Solver for diesel spray and combustion.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"

#include "dynamicFvMesh.H"
#include "multivariateScheme.H"
#include "IFstream.H"
#include "OFstream.H"
#include "Switch.H"

#include "engineTime.H"
#include "engineTopoChangerMesh.H"
#include "wedgePolyPatch.H"
#include "symmetryPolyPatch.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{

    //timeSelector::addOptions();
    argList::validOptions.insert("skipPoints", "skip points to reduce file size");
    
    argList::addBoolOption
    (
        "fullMesh",
        "consider the complete mesh"
    );
    
    argList::addOption
    (
        "imposedPistonCenter", 
        "center",
        "specify a vector for the piston center, to get X and Y coordinates for swirl/tumble axis. Eg, '(0 0 0)'"
    );
        
#   include "setRootCase.H"
#   include "createEngineTime.H"

    instantList timeDirs = timeSelector::select0(runTime, args);

    fileName path = args.globalCaseName();
    
    const bool fullMesh = args.optionFound("fullMesh");
    
    vector imposedPistonCenter(vector::zero);
    if (args.optionReadIfPresent("imposedPistonCenter", imposedPistonCenter))
    {
        Info<< "Piston center imposed by the user = " << imposedPistonCenter << endl;
    } 

    OFstream chargeMotionsCylinder(path+"/chargeMotionsCyl.out");
    OFstream chargeMotionsKinEnCylinder(path+"/chargeMotionsKinEnCyl.out");
    OFstream kEpsKUuPCyl(path+"/kEpsKUuP.out");
    OFstream baricenterInerRadii(path+"/baricenterInerRadii.out");
    
    forAll(timeDirs, timeI)
    {

        runTime.setTime(timeDirs[timeI], timeI);

        Info<< "Crank Angle = " << runTime.timeName() << endl;

        #include "createEngineDynamicMesh.H"
        
        bool twoD = false;

        // Check if the case is 2D wedge
        const polyBoundaryMesh& bMesh = mesh.boundaryMesh();
        bool symPlaneExist = false;
        bool wedgeExist = false;
        label patches[2];
        label n=0;

        // check for the type of boundary condition
        forAll(bMesh, patchi)
        {
            if (isA<symmetryPolyPatch>(bMesh[patchi]))
            {
                symPlaneExist = true;
            }
            else if (isA<wedgePolyPatch>(bMesh[patchi]))
            {
                wedgeExist = true;
                patches[n++] = patchi;
            }
        }

        // if wedge exist we assume that this is a 2D run.
        twoD = wedgeExist;

        volVectorField U
        (
            IOobject
            (
                "U",
                runTime.timeName(),
                mesh,
                IOobject::MUST_READ,
                IOobject::AUTO_WRITE
            ),
            mesh
        );

        volScalarField magU
        (
            IOobject
            (
                "magU",
                runTime.timeName(),
                mesh,
                IOobject::MUST_READ,
                IOobject::AUTO_WRITE
            ),
            mag(U)
        );

        volScalarField K
        (
            IOobject
            (
                "K",
                runTime.timeName(),
                mesh,
                IOobject::MUST_READ,
                IOobject::AUTO_WRITE
            ),
            0.5*sqr(magU)
        );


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
/*        
        volScalarField rho
        (
            IOobject
            (
                "rho",
                runTime.timeName(),
                mesh,
                IOobject::MUST_READ,
                IOobject::AUTO_WRITE
            ),
            mesh
        );
*/        
        autoPtr<volScalarField> rho(NULL);
        bool rhoExist = false;
        
        IOobject rhoHeader
        (
            "rho",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ
        );

        // check if field exists and can be read
        if (rhoHeader.typeHeaderOk<volScalarField>(true))
        {

            rho.reset
            (
                new volScalarField
                (
                    IOobject
                    (
                        "rho",
                        runTime.timeName(),
                        mesh,
                        IOobject::MUST_READ,
                        IOobject::AUTO_WRITE
                    ),
                    mesh
                )
            );
            
            rhoExist = true;

        }
        else
        {
            rhoExist = false;
        }
        
        //Info << "k max = " << max(k).value() << endl;
        //Info << "k min = " << min(k).value() << endl;
        
        volScalarField uprime = sqrt(2.0/3.0*k);
        
        //Info << "uprime max = " << max(uprime).value() << endl;
        //Info << "uprime min = " << min(uprime).value() << endl;
        
        //Info << "epsilon max = " << max(epsilon).value() << endl;
        //Info << "epsilon min = " << min(epsilon).value() << endl;
        
        
        label cylinderZoneID = -1;

        if(mesh.cellZones().findZoneID("cylinderOutputCells") > -1)
        {
            cylinderZoneID = mesh.cellZones().findZoneID("cylinderOutputCells");
        }

        word cylinderZoneName("none");

        if(cylinderZoneID < 0)
        {
            cylinderZoneName = word(runTime.engineDict().lookup("cylinderSetName"));
            cylinderZoneID =  mesh.cellZones().findZoneID(cylinderZoneName);
        }

        if
        (
            (
                (cylinderZoneID > -1) 
                || 
                fullMesh
            )
            &&
            rhoExist
        )
        {
        
            labelList cylinderOutputAddressing(0);
            
            if(fullMesh)
            {
                cylinderOutputAddressing.setSize(rho().size(), -1);
                forAll(rho(), celli)
                {
                    cylinderOutputAddressing[celli] = celli;
                }
            }
            else
            {
                cylinderOutputAddressing = mesh.cellZones()[cylinderZoneID];
            }
            
            vector tumbleCenter(vector::zero);

            Switch imposeTumbleCenter(false);

            if(runTime.engineDict().found("imposeTumbleCenter"))
            {
                imposeTumbleCenter = Switch(runTime.engineDict().lookup("imposeTumbleCenter"));
            }

            if(imposeTumbleCenter)
            {
                vector imposedTumbleCenter(runTime.engineDict().lookup("userDefinedTumbleCenter"));
                tumbleCenter = imposedTumbleCenter;
                Info << "Imposed tumble center is : " << tumbleCenter << endl;
            }
            else
            {
                label pistonPatchID = -1;
                pistonPatchID = mesh.boundaryMesh().findPatchID("piston");

                label linerPatchID = -1;
                linerPatchID = mesh.boundaryMesh().findPatchID("liner");

                scalarField pistonProjectedArea(mesh.boundary()[pistonPatchID].size(), 0);
                vectorField pistonProjectedAreaCoords(mesh.boundary()[pistonPatchID].size(), vector::zero);

                forAll(pistonProjectedArea, facei)
                {
                    pistonProjectedArea[facei] = mesh.boundaryMesh()[pistonPatchID].faceAreas()[facei] & vector(0,0,-1);
                    pistonProjectedAreaCoords[facei] = mesh.boundaryMesh()[pistonPatchID].faceCentres()[facei] * pistonProjectedArea[facei];
                }

                scalar totPistonProjectedArea = sum(pistonProjectedArea);
                vector totPistonProjectedAreaCoords = sum(pistonProjectedAreaCoords);

                reduce(totPistonProjectedArea, sumOp<scalar>());
                reduce(totPistonProjectedAreaCoords, sumOp<vector>());

                vector pistonCenter = totPistonProjectedAreaCoords/totPistonProjectedArea;

                if (!args.optionFound("imposedPistonCenter"))
                {
                    Info << "piston center is : " << pistonCenter << endl;
                }

                scalarField linerArea(mesh.boundary()[linerPatchID].size(), 0);
                vectorField linerAreaCoords(mesh.boundary()[linerPatchID].size(), vector::zero);

                forAll(linerArea, facei)
                {
                    linerArea[facei] = mag(mesh.boundaryMesh()[linerPatchID].faceAreas()[facei] & vector(1,0,0));
                    linerAreaCoords[facei] = mesh.boundaryMesh()[linerPatchID].faceCentres()[facei] * linerArea[facei];
                }


                scalar totLinerArea = sum(linerArea);
                vector totLinerAreaCoords = sum(linerAreaCoords);

                reduce(totLinerArea, sumOp<scalar>());
                reduce(totLinerAreaCoords, sumOp<vector>());

                vector linerCenter = totLinerAreaCoords/totLinerArea;

                Info << "liner center is : " << linerCenter << endl;

                vector computedTumbleCenter(pistonCenter.x(),pistonCenter.x(),linerCenter.z());
                
                if (args.optionFound("imposedPistonCenter"))
                {
                    computedTumbleCenter = vector(imposedPistonCenter.x(),imposedPistonCenter.y(),linerCenter.z());
                }
                
                tumbleCenter = computedTumbleCenter;

                Info << "tumble center is : " << tumbleCenter << endl;
            }


            // Compute tumble and swirl numbers, as well as the related velocities and kinetic energies
            
            vector chargeMotionComponents(vector::zero);
            vector chargeMotionVelocityComponents(vector::zero);
            scalar totalTumbleVelocity;

            scalar engineRadPerSec = 2.0 * constant::mathematical::pi * runTime.rpm().value() / 60.0;

            vector angMomentum(vector::zero);
            scalar engineMomentum(0);
            scalar denomForVelCalc(0);
             
            forAll(cylinderOutputAddressing, i)
            {
                label curCell = cylinderOutputAddressing[i];
                
                vector dist = mesh.cellCentres()[curCell] - tumbleCenter;

                if(twoD)
                {
                    dist = vector(mesh.cellCentres()[curCell].x(), mesh.cellCentres()[curCell].y(), 0) - vector(tumbleCenter.x(), tumbleCenter.y(), 0);            
                }
                
                angMomentum += rho()[curCell] * dist ^ U[curCell] * mesh.V()[curCell];
                engineMomentum += rho()[curCell] * magSqr(dist) * engineRadPerSec * mesh.V()[curCell];
                denomForVelCalc += rho()[curCell] * mag(dist) * mesh.V()[curCell];

            }
            
            reduce(angMomentum, sumOp<vector>());
            reduce(engineMomentum, sumOp<scalar>());
            reduce(denomForVelCalc, sumOp<scalar>());

            chargeMotionComponents = (angMomentum / (engineMomentum+SMALL)); // Tumble and swirl numbers
            chargeMotionVelocityComponents = (angMomentum / (denomForVelCalc+SMALL)); // Tumble and swirl velocities
            totalTumbleVelocity = ::sqrt(::sqr(chargeMotionVelocityComponents[0]) + ::sqr(chargeMotionVelocityComponents[1])); // Total Tumble velocity

            chargeMotionsCylinder << runTime.timeName() << "\t" << chargeMotionComponents[0] << "\t" << chargeMotionComponents[1] << "\t" << chargeMotionComponents[2] << "\t" << chargeMotionVelocityComponents[0] << "\t" << chargeMotionVelocityComponents[1] << "\t" << chargeMotionVelocityComponents[2] << "\t" << totalTumbleVelocity << endl;
            
            scalar Kyz = 0.5*::sqr(chargeMotionVelocityComponents[0]); // Kinetic energy of tumble around x-axis
            scalar Kxz = 0.5*::sqr(chargeMotionVelocityComponents[1]); // Kinetic energy of tumble around y-axis
            scalar Kxy = 0.5*::sqr(chargeMotionVelocityComponents[2]); // Kinetic energy of swirl
            scalar KTotTumble = 0.5*::sqr(totalTumbleVelocity);
            
            chargeMotionsKinEnCylinder << runTime.timeName() << "\t" << Kyz << "\t" << Kxz << "\t" << Kxy << "\t" << KTotTumble << endl;
            
            
            // Compute average values of in-cylinder fields and baricenter
            
            scalar vSet = 0.0;
            scalar cylMassSet = 0.0;

            scalar kAv = 0.0;
            scalar epsAv = 0.0;
            scalar KAv = 0.0;
            scalar magUAv = 0.0;
            scalar uPAv = 0.0;             
            
            vector totPos = vector::zero;
            

            forAll(cylinderOutputAddressing, i)
            {
                label curCell = cylinderOutputAddressing[i];

                vSet += mesh.V()[curCell];

                scalar dm = rho()[curCell] * mesh.V()[curCell];
                cylMassSet += dm;

                kAv += k[curCell] * dm;
                epsAv += epsilon[curCell] * dm;
                KAv += K[curCell] * dm;
                magUAv += magU[curCell] * dm;
                uPAv += uprime[curCell] * dm;
                
                totPos += rho()[curCell] * mesh.C()[curCell] * mesh.V()[curCell];
            }
            
            reduce(vSet, sumOp<scalar>());
            reduce(cylMassSet, sumOp<scalar>());
            
            reduce(kAv, sumOp<scalar>());
            reduce(epsAv, sumOp<scalar>());
            reduce(KAv, sumOp<scalar>());
            reduce(magUAv, sumOp<scalar>());
            reduce(uPAv, sumOp<scalar>());            
            
            reduce(totPos, sumOp<vector>());
            
            scalar kAvCyl = kAv/cylMassSet;
            scalar epsAvCyl = epsAv/cylMassSet;
            scalar KAvCyl = KAv/cylMassSet;
            scalar magUAvCyl = magUAv/cylMassSet;
            scalar uPAvCyl = uPAv/cylMassSet;
            
            vector meanPos = totPos/cylMassSet; //baricenter
            
            kEpsKUuPCyl << runTime.timeName() << "\t" << kAvCyl << "\t" << epsAvCyl << "\t" << KAvCyl << "\t" << magUAvCyl << "\t" << uPAvCyl << endl;
            
            //kEpsKUuPCyl << runTime.timeName() << "\t" << k.weightedAverage(mesh.V()).value() << "\t" << epsilon.weightedAverage(mesh.V()).value() << "\t" 
            //            << K.weightedAverage(mesh.V()).value() << "\t" << magU.weightedAverage(mesh.V()).value() << "\t" << uprime.weightedAverage(mesh.V()).value() << endl;

            
            // Compute inertia radii (swirl and tumble)
            
            scalar inertiaRadiusSwirlN = 0;
            scalar inertiaRadiusSwirlD = 0;
            
            scalar inertiaRadiusTumbleXN = 0;
            scalar inertiaRadiusTumbleXD = 0;
            
            scalar inertiaRadiusTumbleYN = 0;
            scalar inertiaRadiusTumbleYD = 0;
            
            forAll(cylinderOutputAddressing, i)
            {
                label curCell = cylinderOutputAddressing[i];
                
                vector centre = mesh.C()[curCell];
                scalar vol = mesh.V()[curCell];
                scalar density = rho()[curCell];
                
                inertiaRadiusSwirlN += density*vol*(::sqr(centre.x() - meanPos.x()) + ::sqr(centre.y() - meanPos.y()));
                inertiaRadiusSwirlD += density*vol*::sqrt((::sqr(centre.x() - meanPos.x()) + ::sqr(centre.y() - meanPos.y())));
                
                inertiaRadiusTumbleXN += density*vol*(::sqr(centre.z() - meanPos.z()) + ::sqr(centre.y() - meanPos.y()));
                inertiaRadiusTumbleXD += density*vol*::sqrt((::sqr(centre.z() - meanPos.z()) + ::sqr(centre.y() - meanPos.y())));
                
                inertiaRadiusTumbleYN += density*vol*(::sqr(centre.x() - meanPos.x()) + ::sqr(centre.z() - meanPos.z()));
                inertiaRadiusTumbleYD += density*vol*::sqrt((::sqr(centre.x() - meanPos.x()) + ::sqr(centre.z() - meanPos.z())));
            }
            
            reduce(inertiaRadiusSwirlN, sumOp<scalar>());
            reduce(inertiaRadiusSwirlD, sumOp<scalar>());
            
            reduce(inertiaRadiusTumbleXN, sumOp<scalar>());
            reduce(inertiaRadiusTumbleXD, sumOp<scalar>());
            
            reduce(inertiaRadiusTumbleYN, sumOp<scalar>());
            reduce(inertiaRadiusTumbleYD, sumOp<scalar>());
                    
            scalar inertiaRadiusSwirl = inertiaRadiusSwirlN/inertiaRadiusSwirlD;
            scalar inertiaRadiusTumbleX = inertiaRadiusTumbleXN/inertiaRadiusTumbleXD;
            scalar inertiaRadiusTumbleY = inertiaRadiusTumbleYN/inertiaRadiusTumbleYD;
            
            if(Pstream::master())
            {
                baricenterInerRadii << runTime.timeName() << "\t" << meanPos.x() << "\t" << meanPos.y() << "\t" << meanPos.z() << "\t" 
                                        << inertiaRadiusSwirl << "\t" << inertiaRadiusTumbleX << "\t" << inertiaRadiusTumbleY << endl;
            }    
            
            Info<< "Succesfully post-processed!\n" << endl;
        }
        else
        {
            Info<< "Do nothing because:" << endl;
            
            if(!rhoExist)
            {
                Info << "rho field DOES NOT EXIST!\n" << endl;
            }
            else
            {
                Info << "cylinderZoneID was NOT FOUND and fullMesh option was NOT SPECIFIED!\n" << endl;
            }
        }

    }        
      

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
