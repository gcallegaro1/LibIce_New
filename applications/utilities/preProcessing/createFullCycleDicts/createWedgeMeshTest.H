// **** Create the MESH TEST of type WEDGE

if(currentPhase == COMPRESSION)
{
    Info<< "--------------------------------" << endl;
    Info<< "    Running extrudeMesh utility on final mesh to create a wedge mesh" << nl << endl;



    //- Search latest-time mesh directory and define new time mesh
    #include "createTime.H"

    Info<< "    ---> Searching for latest time mesh directory" << nl << endl;

    scalar startAngle = runTime.deltaTValue();  //deltaTValue on controlDict is the 1st printed mesh time
    scalar deltaAngle = runTime.deltaTValue();
    scalar angleFound = -GREAT;
    bool foundAngle = false;
    scalar curAngle = startAngle;

    label nIter = 0;

    do
    {
        word dirToCheck = caseName;
        dirToCheck += "/";
        //Info << "dirToCheck pre = " << dirToCheck << endl;
        dirToCheck += Foam::name(curAngle);
        //Info << "dirToCheck post = " << dirToCheck << endl;
            
        if
        (
            dirExist(dirToCheck)
        )
        {
            foundAngle = true;
            angleFound = curAngle;
            curAngle = curAngle+deltaAngle;
            nIter++;
        }
        else
        {
            break;
        }
        
    }while(nIter < 100000);

    if(!foundAngle)
    {
        FatalErrorIn("Mesh was not generated, cannot find reconstructed mesh directory") << abort(FatalError);
    }
    else
    {
        Info<< "    ---> Mesh found at directory " << angleFound << nl << endl;
    }



    Info<< "    ---> Copy latest time mesh inside constant folder" << nl << endl;

    //- --> Backup previous polyMesh inside "constant" folder
    cmd = "mv "+caseConstantFolder+"/polyMesh ";
    cmd += caseConstantFolder+"/polyMesh.bak";
    systemc(cmd,debug,writeOnlyCommands);
    
    //- --> Copy latest-time polyMesh inside "constant" folder
    cmd = "cp -r " + caseName + "/" + Foam::name(angleFound) + "/polyMesh ";
    cmd += caseConstantFolder;
    systemc(cmd, debug, writeOnlyCommands);



    Info<< "    ---> Running extrudeMesh utility" << nl << endl;

    //- Run extrudeMesh
    cmd = "extrudeMesh -case "+caseName;
    cmd += " > "+caseName+"/wedgeMesh.extrudeMesh.log";
    systemc(cmd,debug,writeOnlyCommands);
    
    
    
    Info<< "    ---> Copy wedge mesh inside " << Foam::name(curAngle) << " time folder" << endl;
    
    //- --> Create new mesh time folder
    cmd = "mkdir "+caseName+"/"+Foam::name(curAngle);
    systemc(cmd,debug,writeOnlyCommands);
    
    //- --> Move new polyMesh inside new mesh time folder
    cmd = "mv "+caseConstantFolder+"/polyMesh ";
    cmd += caseName+"/"+Foam::name(curAngle);
    systemc(cmd,debug,writeOnlyCommands);
    
    //- --> Restore previous polyMesh inside "constant" folder
    cmd = "mv "+caseConstantFolder+"/polyMesh.bak ";
    cmd += caseConstantFolder+"/polyMesh";
    systemc(cmd,debug,writeOnlyCommands);
    

    Info<< "--------------------------------" << endl;
}
