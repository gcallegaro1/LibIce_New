/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Application
    mapFields

Description
    Maps volume fields from one mesh to another, reading and
    interpolating all fields present in the time directory of both cases.
    Parallel and non-parallel cases are handled without the need to reconstruct
    them first.

\*---------------------------------------------------------------------------*/


#include "fvCFD.H"
#include "argList.H"
#include "timeSelector.H"
#include "ReadFields.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "pointFields.H"
#include "uniformDimensionedFields.H"

#include "Cloud.H"
#include "passiveParticle.H"

#include "regIOobject.H"
#include "zeroGradientFvPatchFields.H"
#include "interpolation.H"
#include "meshSearch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "map volume fields from one mesh to another"
    );

    argList::noParallel();
    argList::validArgs.append("sourceCase");

    argList::addOption
    (
        "sourceRegion",
        "word",
        "specify the source region"
    );
    argList::addOption
    (
        "targetRegion",
        "word",
        "specify the target region"
    );

    argList args(argc, argv);

    if (!args.check())
    {
        FatalError.exit();
    }

    fileName rootDirTarget(args.rootPath());
    fileName caseDirTarget(args.globalCaseName());

    const fileName casePath = args[1];
    const fileName rootDirSource = casePath.path();
    const fileName caseDirSource = casePath.name();

    Info<< "Source: " << rootDirSource << " " << caseDirSource << endl;
    word sourceRegion = fvMesh::defaultRegion;
    if (args.optionFound("sourceRegion"))
    {
        sourceRegion = args["sourceRegion"];
        Info<< "Source region: " << sourceRegion << endl;
    }

    Info<< "Target: " << rootDirTarget << " " << caseDirTarget << endl;
    word targetRegion = fvMesh::defaultRegion;
    if (args.optionFound("targetRegion"))
    {
        targetRegion = args["targetRegion"];
        Info<< "Target region: " << targetRegion << endl;
    }

    Info<< "\nCreate databases as time" << endl;

    Time runTimeSource
    (
        Time::controlDictName,
        rootDirSource,
        caseDirSource
    );

    instantList timeDirs = timeSelector::select0(runTimeSource, args);

    Foam::label startTime = 0;
    Foam::label endTime = runTimeSource.size();

    Time runTimeTarget
    (
        Time::controlDictName,
        rootDirTarget,
        caseDirTarget
    );

    Info<< "Create meshes\n" << endl;

    fvMesh meshSource
    (
        IOobject
        (
            sourceRegion,
            runTimeSource.timeName(),
            runTimeSource
        )
    );

    fvMesh meshTarget
    (
        IOobject
        (
            targetRegion,
            runTimeTarget.timeName(),
            runTimeTarget
        )
    );


    // get the available time-steps
    instantList Times = runTimeSource.times();

    #include "createFields.H"

    Info << "startTime = " << startTime << endl;
    Info << "endTime = " << endTime << endl;

    forAll(timeDirs, timeI)
    {

        runTimeSource.setTime(timeDirs[timeI], timeI);
        runTimeTarget.setTime(timeDirs[timeI], timeI);

        if (runTimeSource.value() >= tStart)
        {
            meshSource.readUpdate();

            Info << "Time = " << runTimeSource.value() << endl;

            Info<< "Source mesh size: " << meshSource.nCells() << tab
                << "Target mesh size: " << meshTarget.nCells() << nl << endl;

            IOobject voidFracHeader
            (
                "voidFrac",
                runTimeSource.timeName(),
                meshSource,
                IOobject::NO_READ
            );

            volScalarField IOT
            (
                IOobject
                (
                    "IOT",
                    runTimeTarget.timeName(),
                    meshTarget,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                meshTarget,
                dimensionedScalar("zero", dimLength, 0.0),
                zeroGradientFvPatchScalarField::typeName
            );


            if(voidFracHeader.typeHeaderOk<volScalarField>(true))
            {
                Info << "found void fraction" << endl;

                volScalarField voidFrac
                (
                    IOobject
                    (
                        "voidFrac",
                        runTimeSource.timeName(),
                        meshSource,
                        IOobject::MUST_READ,
                        IOobject::AUTO_WRITE
                    ),
                    meshSource
                );

                Info << "voidFrac max = " << max(voidFrac).value() << ", voidFrac min = " << min(voidFrac).value() << endl;


                autoPtr<interpolation<scalar> > voidFracInterpolator
                (
                    interpolation<scalar>::New(interpolationSchemes, voidFrac)
                );

                meshSearch ms(meshSource);

                forAll(meshTarget.C(), celli)
                {

                    //Info << "celli = " << celli << ", size = " << meshTarget.C().size() << endl;

                    scalar integratedVoidFraction = 0;

                    scalar px = meshTarget.C()[celli].x();
                    scalar pz = meshTarget.C()[celli].z();
                    scalarField pLine(nPoints+1);
                    scalar deltay = (maxY-minY)/nPoints;

                    //Info << "setting pLine" << endl;

                    forAll(pLine, pi)
                    {
                        pLine[pi] = pi*deltay;
                    }

                    //Info << "pLine set" << endl;

                    scalarField interpolatedVF(nPoints+1, 0);

                    //Info << "interpolatedVF set" << endl;

                    forAll(interpolatedVF, pi)
                    {
                        vector curPointPosition(px, pLine[pi], pz);
                        //Info << "interpolatedVF set" << endl;

//                        Info << "search for " << curPointPosition << endl;
//                        label cellIndex = ms.findCell(curPointPosition,0,true);
//                        label cellIndex = ms.findCell(curPointPosition);
                        label cellIndex = ms.findNearestCell(curPointPosition);

                        if(cellIndex > -1)
                        {

                            //Info << "point = " << curPointPosition << ", cell = " << cellIndex << endl;

                            interpolatedVF[pi] = voidFracInterpolator().interpolate
                            (
                                curPointPosition,
                                cellIndex
                            );
                        }
                    }

                    for(label i = 1; i < pLine.size(); i++)
                    {
                        IOT[celli] += 0.5*(pLine[i] - pLine[i-1])*(interpolatedVF[i]+interpolatedVF[i-1]);
                    }

                }

                IOT.write();

            }
            
            scalarField maxPenetration(thresholds.size(), 0);

            forAll(IOT, celli)
            {
                scalar distance = (meshTarget.C()[celli] - injectorPosition) & axis;
                forAll(thresholds, ti)
                {
                    if
                    (
                        IOT[celli] > thresholds[ti]
                        &&
                        distance > maxPenetration[ti]
                    )
                    {
                        maxPenetration[ti] = distance;
                    }
                }
            }

            forAll(thresholds, ti)
            {
                *voidFractionPenetrations[ti] << runTimeTarget.timeName() << "\t" << maxPenetration[ti] << endl;
            }


        }

    }

    Info<< "\nEnd\n" << endl;

    return 0;
}


// ************************************************************************* //
