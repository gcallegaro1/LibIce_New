// - move STL points

label nLifts(0);  //int(maxDisplacement/displacementStep);

OStringStream sLiftS;

fileName outStlName;

word sLift;

List<vector> pistonDisplacement(0);

List<vector> valveDisplacement(3);

List<scalarField> lift(2);

// store indexes of the patches to move
List<labelList> patchIndexList(3);

graph liftProfileIntake
(
    "theta",
    "lift",
    "intake",
    intakeLifts
);

graph liftProfileExhaust
(
    "theta",
    "lift",
    "intake",
    exhaustLifts
);


nLifts = crankAngles.size();

pistonDisplacement.resize(nLifts);


forAll(crankAngles, crankI)
{
    scalar dispIntake =
        convertToMeters
       *(
            displacement
            (
                crankAngles[crankI],
                liftProfileIntake
            )
            - intakeMinLift
        );

    dispIntake *= pos(dispIntake);
    
    lift[INTAKE].append
    (
        dispIntake

    );

    scalar dispExhaust =
        convertToMeters
       *(
           displacement
           (
               crankAngles[crankI],
               liftProfileExhaust
           )
           - exhaustMinLift
       );

    dispExhaust *= pos(dispExhaust);
    
    lift[EXHAUST].append
    (
        dispExhaust
    );

    Info << "lift[INTAKE] = " << lift[INTAKE] << endl;
    Info << "lift[EXHAUST] = " << lift[EXHAUST] << endl;

}


forAll(crankAngles,thetaI)
{
    const scalar theta = runTime.degToTime(crankAngles[thetaI]);
    runTime.setTime(theta,thetaI);
    //vector cylinderAxis = valveAxis[patchNameForNormal.size()-1];
    pistonDisplacement[thetaI]=
        //(runTime.pistonPosition(theta)-runTime.clearance().value())
        (runTime.pistonPosition(crankAngles[thetaI])-runTime.clearance().value())
       *(-cylinderAxis);    //fioccmar         -runTime.clearance().value()
}


// build a PtrList to the n. surfaces (n=nLifts)
PtrList<triSurface> triSurfacePtrList(nLifts);

PtrList<pointField> pointFieldPtrList(nLifts);

forAll(triSurfacePtrList, liftI)
{
    triSurfacePtrList.set
    (
        liftI,
        new triSurface
        (
            combinedSurf
        )
    );

    pointFieldPtrList.set
    (
        liftI,
        new pointField
        (
            oldPoints
        )
    );
}

for(label k=0; k<patchesToMove.size(); k++)
{
    patchIndexList[k].setSize(patchesToMove[k].size(),-1);

    //Info<< "patchIndexList[" << k << "] = "
    //    << patchIndexList[k].size() << endl;

    forAll(combinedSurf.patches(), patchi)
    {
        forAll(patchesToMove[k], i)
        {
            if(patchesToMove[k][i] == combinedSurf.patches()[patchi].name())
            {
                Info << "Moving patch: " << patchesToMove[k][i] << endl;
                patchIndexList[k][i]=patchi;
            }
        }
    }
    Field<int> check(patchIndexList[k]);
    if (min(check) < 0)
    {
        FatalErrorIn("moveSTLPoints.H") << nl
            << "Not all patches to move have been found. "
            << "Check definition" << endl
            << exit(FatalError);
    }
    
}


Info << endl;

// Construct new surface mesh
forAll(pointFieldPtrList, liftI)
{
    Info << "crankAngles[liftI]: " << crankAngles[liftI] << endl;

    for(label k=0; k<patchesToMove.size(); k++)
    {
        boolList moved(oldPoints.size(), false);

        if (k<patchesToMove.size()-1)
        {
            // valve
            // monto: no signs, for axis direction is already corrected. See
            // comment on line 20 in calculateSurfaceNormals.H
            valveDisplacement[k] = lift[k][liftI]*valveAxis[k];
            
            Info<< "valve lift[" << k << "] = "
                << mag(valveDisplacement[k]) << " [mm]" << endl;
        }
        else
        {
            // piston
            valveDisplacement[k] = pistonDisplacement[liftI];
            Info<< "piston displacement[" << k << "] = "
                << mag(valveDisplacement[k]) << " [mm]" << endl;
        }

        forAll(patchIndexList[k], patchN)
        {
            forAll(labelledCombSurf, i)
            {
                if(labelledCombSurf[i].region() == patchIndexList[k][patchN])
                {
                    forAll(labelledCombSurf[i], j)
                    {
                        if(!moved[labelledCombSurf[i][j]])
                        {
                            pointFieldPtrList[liftI][labelledCombSurf[i][j]] +=
                                valveDisplacement[k];
                            moved[labelledCombSurf[i][j]] = true;
                        }
                    }
                }
            }
        }

        moved=false;
    }

    triSurface tempSurf
    (
        triSurfacePtrList[liftI],
        triSurfacePtrList[liftI].patches(),
        pointFieldPtrList[liftI],
        true
    );

    word crankAngleName = Foam::name(crankAngles[liftI]);
    
    #include "getCrankAngleName.H"

    sLiftS << crankAngleName;
    sLift = sLiftS.str();
    sLiftS.rewind();

    outStlName = runTime.rootPath()/runTime.caseName()/runTime.constant()/"triSurface"/("crankAngle_"+ sLift +".stl");


    Info << "Writing STL file: " << outStlName << "... ";
    tempSurf.write(outStlName);
    Info << "done." << endl << endl;

    tempSurf.clearOut();
}

//    surf2.checkTriangles(true);
//    surf2.checkEdges(true);
//    surf2.cleanup(true);

Info << endl;
Info << "Move STL points terminated ... \n" << endl;
