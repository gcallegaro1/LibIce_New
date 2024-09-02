// * * * Move STL points

//-- Preliminary definitions

label nLifts(0);                            //- N. of lifts to handle (hence of STL to move and write)
nLifts = crankAngles.size();


OStringStream sLiftS;                       //- Output stream to handle crank-angle name for STL writing          
word sLift;


fileName outStlName;                        //- Name of moved STL surface



//-- Define lists

List<vector> pistonDisplacement(nLifts);                        //- N. of piston displacements to handle (hence of STL to move and write) //<<<<< WARNING: modify name with "pistonDisplacements"
List<scalarField> lift(patchNameForNormal.size()-1);            //- N. of displacements to handle for each item, which is NOT a piston (hence of STL to move and write) //<<<<< WARNING: modify name with "itemsLifts"
List<vector> valveDisplacement(patchNameForNormal.size());      //- List of components that need to be moved. First 3 elements will be: 0=intake valve; 1=exhaustValve; 2=piston.
                                                                //  Then, all other additional generic moving components. //<<<<< WARNING: modify name with "itemsDisplacements"
                                                                
List<labelList> patchIndexList(patchNameForNormal.size());      //- List of labelLists for the patches to move of each item. First 3 elements will be: 0=intake valve; 1=exhaustValve; 2=piston.
                                                                //  Then, all other additional generic moving components.


PtrList<triSurface> triSurfacePtrList(nLifts);                  //- PtrList to the N. of crank-angles to handle in terms of movement (hence of STL surfaces to write, one per each crank-angle)
PtrList<pointField> pointFieldPtrList(nLifts);                  //- PtrList to the N. of crank-angles to handle in terms of movement (hence of STL surfaces to write, one per each crank-angle)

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



PtrList<graph> componentsLiftsGraphs(patchNameForNormal.size()-1);  //- Lift profiles as graph files. First 2 elements will be: 0=intake valve; 1=exhaustValve.
                                                                    //  Then, all other additional generic moving components.
List<word> componentsLiftsNames(patchNameForNormal.size()-1);       //- Names of components to move, except "piston". First 2 elements will be: 0=intakeValve; 1=exhaustValve.
                                                                    //  Then, all other additional generic moving components.


forAll(componentsLiftsGraphs, itemI)
{
    word graphName = "none";
    
    if(itemI == 0)
    {
        //- Intake valve
        graphName = "intakeValve";
    }
    else if(itemI == 1)
    {
        //- Exhaust valve
        graphName = "exhaustValve";
    }
    else
    {
        //- I-th item
        graphName = componentsToMoveNameList[itemI-2];
    }
    
    componentsLiftsGraphs.set
    (
        itemI,
        new graph
        (
            "theta",
            "lift",
            graphName,
            componentsLifts[itemI]()
        )
    );
    
    componentsLiftsNames[itemI] = graphName;
}


// * * * * * * * Get items displacements * * * * * * * * * //


forAll(crankAngles, crankI)
{

    //- First, loop over all non-piston items. 
    //  First 2 elements will be: 0=intake valve; 1=exhaustValve.
    
    forAll(componentsLiftsGraphs, itemI)
    {
        scalar itemIDisp =
                            convertToMeters
                           *(
                                displacement
                                (
                                    crankAngles[crankI],
                                    componentsLiftsGraphs[itemI]
                                )
                                - componentsMinLifts[itemI]
                            ); 
                            
        Info << "Before pos: " << itemIDisp << endl;//REMOVE
        itemIDisp *= pos(itemIDisp);
        Info << "After pos: " << itemIDisp << endl; //REMOVE
        
        //- Append itemI displacement at crankI 
        lift[itemI].append(itemIDisp);
    }
    
    

    //- Then, handle the piston    
    const scalar theta = runTime.degToTime(crankAngles[crankI]);
    runTime.setTime(theta,crankI);
    
    pistonDisplacement[crankI] =
                                (runTime.pistonPosition(crankAngles[crankI])-runTime.clearance().value())
                               *(-cylinderAxis);
}


Info << "crankAngles = " << crankAngles << endl;
Info << "pistonDisplacement = " << pistonDisplacement << endl;
forAll(lift, itemI)
{
    Info << "lift[" << componentsLiftsNames[itemI] << "] = " << lift[itemI] << endl;
}


// * * * * Get list of indexes of patches to move * * * * * * //


forAll(patchesToMove, itemI)
{
    //-- Get item name
    word itemIName = "none";
    
    if(itemI == 0)
    {
        //- Intake valve
        itemIName = "intakeValve";
    }
    else if(itemI == 1)
    {
        //- Exhaust valve
        itemIName = "exhaustValve";
    }
    else if(itemI == 2)
    {
        //- Piston
        itemIName = "piston";
    }
    else
    {
        //- I-th item
        itemIName = componentsToMoveNameList[itemI-3];
    }
    
    
    //-- Get item patches to move indexes
    patchIndexList[itemI].setSize(patchesToMove[itemI].size(),-1);
    
    forAll(combinedSurf.patches(), patchI)
    {
        forAll(patchesToMove[itemI], patchToMoveI)
        {
            if(patchesToMove[itemI][patchToMoveI] == combinedSurf.patches()[patchI].name())
            {
                Info << "Found moving patch: " << patchesToMove[itemI][patchToMoveI] << endl;
                patchIndexList[itemI][patchToMoveI] = patchI;
            }
        }
    }
    
    
    //-- Check if all patches to move indexes have been found
    Field<int> check(patchIndexList[itemI]);
    
    if (min(check) < 0)
    {
        FatalErrorIn("createEngineSTL/moveSTLPoints.H") << nl
            << "Not all patches to move of item " << itemIName
            <<" have been found. "
            << "Check definition" << endl
            << exit(FatalError);
    }
}


// * * * * Create all deformed STL surfaces * * * * * * //

forAll(pointFieldPtrList, liftI)
{
    Info << nl << "crankAngles[liftI]: " << crankAngles[liftI] << endl;

    forAll(patchesToMove, itemI)
    {
        //-- Get item name
        word itemIName = "none";
        
        if(itemI == 0)
        {
            //- Intake valve
            itemIName = "intakeValve";
        }
        else if(itemI == 1)
        {
            //- Exhaust valve
            itemIName = "exhaustValve";
        }
        else if(itemI == 2)
        {
            //- Piston
            itemIName = "piston";
        }
        else
        {
            //- I-th item
            itemIName = componentsToMoveNameList[itemI-3];
        }
        
        
        //-- Move points of itemI
        boolList moved(oldPoints.size(), false);
        
        if(itemI == 2)
        {
            //- Piston
            valveDisplacement[itemI] = pistonDisplacement[liftI];
            
            Info << itemIName << " traslation[" << itemI << "] = "
                 << mag(valveDisplacement[itemI]) << " [m]" << endl;
        }
        else
        {
            //- Intake/exhaust valves 
            //  and all other itmes to move
            
            //- Modify label to jump piston position
            label liftLabel = itemI;
            
            if(itemI > 2)
            {
                liftLabel -= 1;
            }
                        
            //- Calculate points traslation
            valveDisplacement[itemI] = lift[liftLabel][liftI]*valveAxis[itemI];
            
            Info << itemIName << " traslation[" << itemI << "] of lift[" << liftLabel << "] = "
                 << mag(valveDisplacement[itemI]) << " [m]" << endl;
        }
        
        forAll(patchIndexList[itemI], patchN)
        {
            forAll(labelledCombSurf, i)
            {
                if(labelledCombSurf[i].region() == patchIndexList[itemI][patchN])
                {
                    forAll(labelledCombSurf[i], j)
                    {
                        if(!moved[labelledCombSurf[i][j]])
                        {
                            pointFieldPtrList[liftI][labelledCombSurf[i][j]] += valveDisplacement[itemI];
                            moved[labelledCombSurf[i][j]] = true;
                        }
                    }
                }
            }
        }

        moved = false;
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

// * * * * * * * * * * * * * * * * * * * * * * * * * * * //
