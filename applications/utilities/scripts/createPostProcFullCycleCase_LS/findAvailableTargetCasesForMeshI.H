// **** Find available target cases starting with prefix "meshName"

//- Define outside:
//  1) "pathForCase" and "pathForCaseChar" as the path to search the target case folder (it must end with "/").
//  2) "meshName" as the prefix to search.
//  3) "targetCaseStartTimes" and "targetCaseEndTimes" as the DynamicList<scalar> where start/end times of each detected target case will be stored.
//  4) "foundTargetCases" as the number of detected target cases.

label meshNameSize = meshName.size();

DIR *dir; 
struct dirent *diread;


if ((dir = opendir(pathForCaseChar)) != nullptr) 
{
    while ((diread = readdir(dir)) != nullptr) 
    {
        if(debug)
        {
            Info << "    foundFile in " << pathForCase << ": " << diread->d_name << endl;
        }
        
        //- Search for folders starting only with "meshName"
        
        std::string stringMeshName(diread->d_name);
        std::size_t foundMeshNamePrefix = stringMeshName.find(meshName);
        
        if(debug)
        {
            Info << "    After foundMeshNamePrefix = " << foundMeshNamePrefix << " : std::string::npos = " << std::string::npos << endl;
        }
        
        if (foundMeshNamePrefix!=std::string::npos)
        {
            foundTargetCases++;
            
            //- Get the start-end time values
            char* pEnd;
            std::string stringMeshStartEndTimes;
            std::string stringMeshStartTime;
            std::string stringMeshEndTime;
            scalar meshStartTime = 0;
            scalar meshEndTime = 0;
            
            //- Search the 1st "_" occurrence
            
            std::size_t foundAngAfterFirstLine = stringMeshName.find("_");
            
            if (foundAngAfterFirstLine!=std::string::npos)
            {
                //- Case where angle is after "_"
                
                foundAngAfterFirstLine += 1;
                stringMeshStartEndTimes = stringMeshName.substr(foundAngAfterFirstLine);
                
                if(debug)
                {
                    Info << "    After foundAngAfterFirstLine = " << foundAngAfterFirstLine << " : std::string::npos = " << std::string::npos << endl;
                }
                
                //- Search the 2nd "_" occurrence               
                std::size_t foundAngAfterSecondLine = stringMeshStartEndTimes.find("_");
                                                
                if (foundAngAfterSecondLine!=std::string::npos)
                {
                    //- Get startTime
                    stringMeshStartTime = stringMeshStartEndTimes.substr(0,foundAngAfterSecondLine);
                
                    //- Get endTime
                    foundAngAfterSecondLine += 1;
                    stringMeshEndTime = stringMeshStartEndTimes.substr(foundAngAfterSecondLine);
                
                    if(debug)
                    {
                        Info << "    After foundAngAfterSecondLine = " << foundAngAfterSecondLine << " : std::string::npos = " << std::string::npos << endl;
                    }
                }
                
            }
            
            //---> Convert stringMeshStartTime to scalar
            meshStartTime = strtod(stringMeshStartTime.c_str(),&pEnd);
            
            //---> Convert stringMeshEndTime to scalar
            meshEndTime = strtod(stringMeshEndTime.c_str(),&pEnd); 
            
            if(debug)
            {
                Info << "    stringMeshStartTime as string = " << stringMeshStartTime << endl;
                Info << "    stringMeshStartTime as scalar = " << meshStartTime << endl;
                Info << "    stringMeshEndTime as string = " << stringMeshEndTime << endl;
                Info << "    stringMeshEndTime as scalar = " << meshEndTime << endl;
            }
            
            
            //- Finally, update target case start/end times
            targetCaseStartTimes.append(meshStartTime);
            targetCaseEndTimes.append(meshEndTime);         
        }
        
    }
    closedir (dir);
} 
else 
{
    perror ("opendir");
    return EXIT_FAILURE;
}

//- Order found target cases with respect to their start-times
//  from min to max values
DynamicList<scalar> orderedStartTimeList(0);
DynamicList<scalar> orderedEndTimeList(0);
scalar prevAllocatedStartTime = -GREAT;
label timesToAllocate = targetCaseStartTimes.size();

while(timesToAllocate > 0)
{
    bool foundTime = false;
    scalar minStartTimeFound = GREAT;
    scalar endTimeFound;
    
    forAll(targetCaseStartTimes, valI)
    {
        scalar timeI = targetCaseStartTimes[valI];
        scalar endTimeI = targetCaseEndTimes[valI];
        
        if
        (
            (timeI > prevAllocatedStartTime)
            &&
            (timeI < minStartTimeFound)
        )
        {
            foundTime = true;
            minStartTimeFound = timeI;
            endTimeFound = endTimeI;
        }
    }
    
    //- Skip allocation if found an already allocated time
    //  (case of equal times inserted in list)
    if(foundTime)
    {
        orderedStartTimeList.append(minStartTimeFound);
        orderedEndTimeList.append(endTimeFound);         
        prevAllocatedStartTime = minStartTimeFound;
    }
             
    timesToAllocate = timesToAllocate-1;
}

targetCaseStartTimes = orderedStartTimeList;
targetCaseEndTimes = orderedEndTimeList;


