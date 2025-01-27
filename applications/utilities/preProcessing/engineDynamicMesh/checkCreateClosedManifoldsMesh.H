// * * * Check if the mesh of the closed manifolds needs to be created * * * //

Info << "--------------------------------" << endl;
Info<< tab << "Checking if meshes for closed manifolds need to be created" << nl << endl;

//- Create the name list of the closed manifolds

DynamicList<word> lastClosedManifoldsMeshNames(0);      //- Last mesh name (e.g. "closedExhaust_124")
DynamicList<word> closedManifoldsMeshNames(0);          //- Original (and initial) mesh name (e.g. "closedExhaust")
word closedManName;
wordList closedManNameList(2);

switch (currentPhase)
{
    case INTAKE:
        {
            closedManName = "closedExhaust";
            lastClosedManifoldsMeshNames.append(closedManName);
            break;
        }
    case EXHAUST:
        {
            closedManName = "closedIntake";
            lastClosedManifoldsMeshNames.append(closedManName);
            break;
        }
    case OVERLAP:
        {
            break;
        }
    case NO_OVERLAP:
        {
            closedManNameList[0] = "closedExhaust";
            closedManNameList[1] = "closedIntake";
            lastClosedManifoldsMeshNames.append(closedManNameList);
            break;
        }
    case COMPRESSION:
        {
            closedManNameList[0] = "closedExhaust";
            closedManNameList[1] = "closedIntake";
            lastClosedManifoldsMeshNames.append(closedManNameList);
            break;
        }
    default:
        FatalErrorIn("engineDynamicMesh/checkCreateClosedManifoldsMesh.H") << endl
            << "Not defined engine phase!" << endl
            << exit(FatalError);
}

label totalClosedManifolds = lastClosedManifoldsMeshNames.size();

if(totalClosedManifolds > 0)
{
    Info << "---> The following manifolds '" << lastClosedManifoldsMeshNames
         << "' are closed during '" << word(enginePhaseName[currentPhase]) << "' phase, hence need to be separately meshed." << endl;

    closedManifoldsMeshNames.append(lastClosedManifoldsMeshNames);
    List<bool> closedManifoldsDirExists(totalClosedManifolds, false);
    List<scalar> maxDurationClosedManifolds(totalClosedManifolds, -1.0);


    //- Read last valid mesh of each closed manifold

    bool debug = false; //REMOVE when embedded as terminal entry to the utility
    bool writeOnlyCommands = false; //REMOVE when embedded as terminal entry to the utility   
    {
        forAll(lastClosedManifoldsMeshNames, meshI)
        {
            word lastClosedManIMeshName = lastClosedManifoldsMeshNames[meshI];
            word closedManIMeshName = closedManifoldsMeshNames[meshI];
            scalar maxDurationClosedManIMesh = -1.0;
            bool closedManIDirExists = false;
            
            if(meshTest)
            {
                lastClosedManIMeshName = "meshTest"+lastClosedManIMeshName;
                closedManIMeshName = "meshTest"+closedManIMeshName;
            }
            
            word pathForClosedManifoldMesh = globalMeshPrefix+"/"; //It must end with "/"
            const char *pathForClosedManifoldMeshChar = (pathForClosedManifoldMesh).c_str();
            
            #include "readLastClosedManifoldMesh.H"
            
            closedManifoldsDirExists[meshI] = closedManIDirExists;
            lastClosedManifoldsMeshNames[meshI] = lastClosedManIMeshName;
            maxDurationClosedManifolds[meshI] = maxDurationClosedManIMesh;
        }
    }


    //- Detect latest snappyHexMeshDict and check if a new mesh has to be created for each closed manifold
    
    forAll(lastClosedManifoldsMeshNames, meshI)
    {
    
        //- Detect latest snappyHexMeshDict for each closed manifold
        
        string currPhaseName = word(enginePhaseName[currentPhase]);

        word pathForSnappyDicts = "system/meshControl/snappyHexMeshDict/"+closedManifoldsMeshNames[meshI]+"/"; //It must end with "/"
        const char *pathForSnappyDictsChar = (pathForSnappyDicts).c_str();

        //- --> Read user-defined "snappyHexMeshDict", if available inside "system/meshControl/snappyHexMeshDict/closedManifoldsMeshNames[meshI]" folder
        #include "readUserSnappyDicts.H"

        //- --> Name and related time of last snappyDict for closedManifoldI
        word lastSnappyDictForClosedManI = userDefSnappyDict;
        word lastSnappyTimeForClosedManI = userDefSnappyTime;



        //- Check if the mesh of each closed manifold needs to be created

        if
        (
            closedManifoldsDirExists[meshI]
            &&
            (maxDurationClosedManifolds[meshI] > iTime)
        )
        {
            Info << "---> Check if " << closedManifoldsMeshNames[meshI] << " needs to be remeshed" << endl;
            
            word fileNewPath = pathForSnappyDicts+lastSnappyDictForClosedManI;
            word fileOldPath = globalMeshPrefix+"/"+lastClosedManifoldsMeshNames[meshI]+"/system/snappyHexMeshDict";
            word basicFolderPath = globalMeshPrefix+"/"+lastClosedManifoldsMeshNames[meshI];  

            bool identicalDicts = identicalFiles(fileNewPath, fileOldPath, basicFolderPath, true);
            
            if(identicalDicts)
            {
                Info << "---> Last closed manifold mesh called '" << lastClosedManifoldsMeshNames[meshI] << "' is STILL VALID!" << endl;
            }
            else
            {
                Info << "---> Last closed manifold mesh called '" << lastClosedManifoldsMeshNames[meshI] << "' is NO MORE VALID!" << endl;

                word closedManIMeshName = closedManifoldsMeshNames[meshI];
                
                if(meshTest)
                {
                    closedManIMeshName = "meshTest"+closedManIMeshName;
                }
                
                //- Add global mesh prefix
                closedManIMeshName = globalMeshPrefix+"/"+closedManIMeshName;
                
                lastClosedManifoldsMeshNames[meshI] = closedManIMeshName+"_"+lastSnappyTimeForClosedManI;
                
                Info << "---> New closed manifold mesh will be created in: " << lastClosedManifoldsMeshNames[meshI] << endl;
                
                Info<< "--------------------------------" << endl;
                Info<< tab << "Creating '" << lastClosedManifoldsMeshNames[meshI] << "'" << nl << endl;
                
                word lastClosedManIMeshName = lastClosedManifoldsMeshNames[meshI];
                closedManIMeshName = closedManifoldsMeshNames[meshI];
                
                #include "createClosedManifoldMesh.H"
            }
        }
        else
        {
            word closedManIMeshName = closedManifoldsMeshNames[meshI];
                
            if(meshTest)
            {
                closedManIMeshName = "meshTest"+closedManIMeshName;
            }
            
            //- Add global mesh prefix
            closedManIMeshName = globalMeshPrefix+"/"+closedManIMeshName;
            
            lastClosedManifoldsMeshNames[meshI] = closedManIMeshName+"_"+Foam::name(iTime);
            
            if(!closedManifoldsDirExists[meshI])
            {
                Info<< "---> Directory '" << lastClosedManifoldsMeshNames[meshI] << "' NOT existing!" << endl;
            }
            else
            {
                Info<< "---> Directory '" << lastClosedManifoldsMeshNames[meshI] << "' MUST be CREATED because:" << nl
                    << tab << tab << "last mesh duration = " << maxDurationClosedManifolds[meshI] << " ends at this time = " << iTime << endl;
            }
            
            Info<< "--------------------------------" << endl;
            Info<< tab << "Creating '" << lastClosedManifoldsMeshNames[meshI] << "'" << nl << endl;

            word lastClosedManIMeshName = lastClosedManifoldsMeshNames[meshI];
            closedManIMeshName = closedManifoldsMeshNames[meshI];
            
            #include "createClosedManifoldMesh.H"
        }
    }
}
else
{
    Info << "--> No closed manifolds are detected during '" << word(enginePhaseName[currentPhase]) << "' phase." << endl;
}


