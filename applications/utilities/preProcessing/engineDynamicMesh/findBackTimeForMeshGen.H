// **** Find new crank-angle back in time for mesh generation

bool debug = false; //REMOVE when embedded as terminal entry to the utility
bool writeOnlyCommands = false; //REMOVE when embedded as terminal entry to the utility   

//- Path for mesh search
word pathForPrevMesh = globalMeshPrefix+"/"; //It must end with "/"
const char *pathForPrevMeshChar = (pathForPrevMesh).c_str();

//- Try to go back of a user-defined time interval
scalar tol = 0.001;
scalar minBackInt = 0.1;
scalar iTimeOld = iTime;
scalar iTimeNew = iTime - backTimeInterval;
iTimeNew = roundScalar(iTimeNew,1,debug);


//- Limit the back-in-time travel to minCALimitCurrPhase
if(iTimeNew < (minCALimitCurrPhase+tol))
{
    iTimeNew = minCALimitCurrPhase + minBackInt;
    iTimeNew = roundScalar(iTimeNew,1,debug);
    
    //- Check if iTimeNew is before iTime
    if(iTimeNew < iTime)
    {
        //- Read validity range of previous mesh 
        word meshName = "case";
        scalar maxMeshTimeVal = iTimeNew;
        scalar prevMeshMaxDuration = -1;
                               
        #include "readMaxDurationPreviousMesh.H"

        //- Check if searching procedure is fine
        if
        (
            (lastMeshTimeVal < (minCALimitCurrPhase+tol))
            &&
            (lastMeshTimeVal > (minCALimitCurrPhase-tol))
        )
        {
            //- Set iTimeNew in between minCALimitCurrPhase + minBackInt
            //  and the max mesh duration at minCALimitCurrPhase
            
            scalar newBackTimeInt = iTime-iTimeNew;
            
            Info << "    ---> WARNING: backTimeInterval limited to " << newBackTimeInt
             << " [CAD] to avoid overcoming min phase limit " << minCALimitCurrPhase << " [CAD]" << endl;
             
            if(newBackTimeInt > minBackInt)
            {
                newBackTimeInt /= 2.0;
                newBackTimeInt = roundScalar(newBackTimeInt,1,debug);
                
                iTimeNew = iTime - newBackTimeInt;
                iTimeNew = roundScalar(iTimeNew,1,debug);
            }
            
            Info << "    ---> ACTUAL backTimeInterval used = " << newBackTimeInt << " [CAD]" << endl;
            Info << "    ---> NEW mesh will be created at = " << iTimeNew << " [CAD]" << endl;
        }
        else
        {
            FatalErrorIn("engineDynamicMesh.C")
            << "Wrong previous mesh case detected!" << nl
            << exit(FatalError);
        }
    }
    else
    {                            
        FatalErrorIn("engineDynamicMesh.C")
            << "Failed attempt in generating a mesh back-in-time, because current mesh at " 
            << iTime << " is too close to minCALimitCurrPhase = " << minCALimitCurrPhase << " [CAD]" << nl
            << "    --> Suggested to IMPROVE MESH DICTIONARIES and RE-CREATE the MESH at Crank Angle = " << minCALimitCurrPhase << " [CAD]" << nl << nl
            << exit(FatalError);
    }
}

//- Get list of meshes already created between iTimeNew and iTimeOld
//  and store validity range of last mesh before iTimeNew.

DynamicList<word> meshesToDelete(0); 

//- Start time of previous mesh with respect to iTimeNew
scalar prevMeshTimeStart = -1;
scalar prevMeshTimeEnd = -1;
                           
{
    word meshName = "case";
    scalar maxMeshTimeVal = iTimeOld;
    scalar prevMeshMaxDuration = -1;
    
    label nIter = 0;

    do
    {
        //- Read validity range of previous mesh 
        #include "readMaxDurationPreviousMesh.H"
            
        if(meshDirExists)
        {
            //- Update current mesh time to find previous mesh recursively
            maxMeshTimeVal = lastMeshTimeVal;
                
            if(lastMeshTimeVal > iTimeNew)
            {
                //- Store mesh name to delete afterwards
                meshesToDelete.append(lastMeshName);                                       
            }
            else
            {
                //- Found previous mesh to iTimeNew!
                break;
            }
            
            nIter++;
        }
        else
        {
            break;
        }
        
    }while(nIter < 100000);

    
    if(prevMeshMaxDuration < 0)
    {
        FatalErrorIn("engineDynamicMesh.C")
            << "Failed attempt in generating a mesh back-in-time, this is the FIRST MESH of the cycle!" << nl
            << "    --> Suggested to IMPROVE MESH DICTIONARIES and RE-CREATE the MESH at Crank Angle = " << iTimeOld << " [CAD]" << nl << nl
            << exit(FatalError);
    }
    
    //- Store validity range of last mesh before iTimeNew.
    prevMeshTimeStart = maxMeshTimeVal;
    prevMeshTimeEnd = prevMeshMaxDuration;
}

//- Check if previous mesh to iTimeNew is valid up to iTimeNew
if(iTimeNew > prevMeshTimeEnd)
{
    FatalErrorIn("engineDynamicMesh.C")
            << "Failed attempt in generating a mesh back-in-time at " << iTimeNew << " [CAD]," << nl
            << "because previous mesh at " << prevMeshTimeStart << " [CAD] is valid only up to " << prevMeshTimeEnd << " [CAD]." << nl
            << "    --> Suggested to IMPROVE MESH DICTIONARIES and RE-CREATE the MESH at Crank Angle = " << prevMeshTimeStart << " [CAD]" << nl << nl
            << exit(FatalError);
}



//- Update startTime value of next mesh generation
Info << "    ---> BACK-IN-TIME attempt: NEW MESH will be create at " << iTimeNew << " [CAD]" << endl;                        
iTime = iTimeNew;



//- iTimeNew seems ok, hence delete all meshes already created between iTimeNew and iTimeOld
label meshToDeleteSize = meshesToDelete.size();

if(meshToDeleteSize > 0)
{
    Info << "    ---> DELETING following meshes: " << meshesToDelete << ", already created inside interval " << iTimeNew << " - " << iTimeOld << " [CAD]" << endl;
    
    forAll(meshesToDelete, meshI)
    {
        //Clean all processors
        word meshNameI = meshesToDelete[meshI];
        
        cmd = "rm -rf "+meshNameI;
        Info << "cmd = " << cmd << endl;
        systemc(cmd);
    }
}
