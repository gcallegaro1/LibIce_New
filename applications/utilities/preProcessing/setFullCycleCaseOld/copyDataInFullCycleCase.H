// **** Set the fullCycleCase with the copied and edited files and dictionaries

Info<< nl << "--------------------------------" << endl;
Info<< "    Set the fullCycleCase" << nl << endl;

forAll(setupFolders, caseI)
{
    word    folderI = caseName+"/"+setupFolders[caseI];
    scalar  startTimeI = setupStartTimes[caseI];
    scalar  endTimeI = setupEndTimes[caseI];
    
    Info<< "    ---> Copying data from folder '" << folderI << "' to:" << nl << endl;

    
    //- Copy inside selected time-interval
    
    label initMeshes = 0;
    scalar deltaT = 0.1;
    scalar smallDeltaT = 0.001;
    
    for
    (
        label deltaTimeI = 0; 
        (startTimeI + (deltaT*deltaTimeI)) < (endTimeI+smallDeltaT); 
        deltaTimeI++
    )
    {
        scalar curAngle = startTimeI + (deltaT*deltaTimeI);
        curAngle = roundScalar(curAngle,1,debug);
        
        word angle = Foam::name(curAngle);
        scalar caseStartTime = curAngle;
        
        #include "getCaseName.H"
              
        word meshNameI = "case"+angle;
        word meshI = caseName+"/"+meshNameI;
        
        bool meshIExists = dirExist(meshI);
        
        if(meshIExists)
        {
            bool timeFolderExists = dirExist(folderI+"/0");
            bool constFolderExists = dirExist(folderI+"/constant");
            bool systemFolderExists = dirExist(folderI+"/system");
            
            word copiedTimeFold = "no";
            word copiedConstFold = "no";
            word copiedSystFold = "no";
            
            if(timeFolderExists)
            {
                //- Copy time folder
                string copyTimeI = "cp -r "+folderI+"/0/* "+meshI+"/"+Foam::name(curAngle);           
                label iRunTime = runCommand(copyTimeI, test, debug);
                
                copiedTimeFold = "YES";
            }
            
            if(constFolderExists)
            {
                //- Copy constant folder
                string copyConstantI = "cp -r "+folderI+"/constant/* "+meshI+"/constant";           
                label iRunConst = runCommand(copyConstantI, test, debug);  
                
                copiedConstFold = "YES"; 
            }
            
            if(systemFolderExists)
            {
                //- Copy system folder
                string copySystemI = "cp -r "+folderI+"/system/* "+meshI+"/system";           
                label iRunSyst = runCommand(copySystemI, test, debug);  
                
                copiedSystFold = "YES"; 
            }
            
            if(timeFolderExists || constFolderExists || systemFolderExists)
            {
                initMeshes++;
            }
                       
            Info<< "         " << meshNameI << ", copied: 0 = " << copiedTimeFold 
                                                    << ", constant = " << copiedConstFold
                                                    << ", system = " << copiedSystFold 
                                                    << endl;            
        }
    }
    
    Info<< nl << "    ---> Set n." << initMeshes << " mesh cases from folder '" << folderI << "'"<< nl << nl << endl;
}
