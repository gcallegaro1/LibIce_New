//- Read all snappyHexMeshDicts defined by the user for the current engine phase

if(debug)
{
    Info << "    Reading snappyHexMeshDicts defined by the user for the current engine phase" << nl << endl;
}

word userDefSnappyDict = "snappyDict_"+currPhaseName;
scalar lastSnappyTime = -1.0;   
word userDefSnappyTime = "";   

DIR *dir; 
struct dirent *diread;


if ((dir = opendir(pathForSnappyDictsChar)) != nullptr) 
{
    while ((diread = readdir(dir)) != nullptr) 
    {
        if(debug)
        {
            Info << "    foundFile in " << pathForSnappyDicts << ": " << diread->d_name << endl;
        }
        
        //- Search for snappyDict files only
        
        std::string stringSnappyDict(diread->d_name);
        std::size_t foundSnappyPrefix = stringSnappyDict.find("snappyDict");
        
        if(debug)
        {
            Info << "    After foundSnappyPrefix = " << foundSnappyPrefix << " : std::string::npos = " << std::string::npos << endl;
        }
        
        if (foundSnappyPrefix!=std::string::npos)
        {
            //- Search for snappyDict of current engine phase
            
            std::size_t foundCurPhaseDict = stringSnappyDict.find(currPhaseName);
            
            if(debug)
            {
                Info << "    After foundCurPhaseDict = " << foundCurPhaseDict << " : std::string::npos = " << std::string::npos << endl;
            }
            
            if (foundCurPhaseDict!=std::string::npos)
            {
                std::string stringSnappySuffix = stringSnappyDict.substr(foundCurPhaseDict);
                
                
                //- Search for snappyDicts specified by the user
                
                std::size_t foundUserCA = stringSnappySuffix.find("_");
                
                if (foundUserCA!=std::string::npos)
                {
                    foundUserCA += 1;
                
                    std::string stringUserCA = stringSnappySuffix.substr(foundUserCA);
                    
                    if(debug)
                    {
                        Info << "    After foundUserCA = " << foundUserCA << " : std::string::npos = " << std::string::npos << endl;
                        Info << "    stringUserCA = " << stringUserCA << endl;
                    }   
                    
                    
                    //- Check if user crank-angle is a digit-only string

                    std::string::const_iterator iterUserCA = stringUserCA.begin();
                    label pointCounter = 0;
                    while (iterUserCA != stringUserCA.end() && (std::isdigit(*iterUserCA) || (*iterUserCA == '.')))
                    {
                        if(*iterUserCA == '.')
                        {
                            pointCounter++;
                        }
                        
                        if(pointCounter < 2)
                        {
                             ++iterUserCA;
                        }
                        else
                        {
                            break;
                        }                      
                    }
                    
                    bool isNumber = !stringUserCA.empty() && iterUserCA == stringUserCA.end();
                    
                    
                    //- Read only snappyDicts ending with a number
                    
                    if(isNumber)
                    {                       
                        char* pEnd;
                        scalar userCA = strtod(stringUserCA.c_str(),&pEnd);
                        scalar userCACorr = roundScalar(userCA,1,debug);
                        word stringUserCACorr = Foam::name(userCACorr); 
                        
                        if(debug)
                        {
                            Info << "    stringUserCA as scalar = " << userCA << " and as scalar corretcted = " << userCACorr << endl;
                            Info << "    stringUserCA as string = " << stringUserCA << " and as string corretcted = " << stringUserCACorr << endl;
                        }
                        
                        
                        
                        //- Check if number is inside phase interval
                        bool inPhaseInterval = false;
                                                
                        #include "checkEnginePhaseRanges.H"                        
                        
                        
                        
                        if(inPhaseInterval)
                        {
                            //- Rescale "iTime" and "userCACorr" in order to be compared
                                                       
                            scalar resITime = 0.0;
                            scalar resUserCACorr = 0.0;
                            
                            if(twoStrokesEngine)
                            {
                                resITime = std::fmod(iTime, 360.0);
                                resUserCACorr = std::fmod(userCACorr, 360.0);
                                
                                if(resITime < EVO)
                                {
                                    resITime += 360;
                                }
                                
                                if(resUserCACorr < EVO)
                                {
                                    resUserCACorr += 360;
                                }
                            }
                            else
                            {
                                resITime = std::fmod(iTime, 720.0);
                                resUserCACorr = std::fmod(userCACorr, 720.0);
                                
                                if(resITime < EVO)
                                {
                                    resITime += 720;
                                }
                                
                                if(resUserCACorr < EVO)
                                {
                                    resUserCACorr += 720;
                                }
                            }
                          
                            if(debug)
                            {
                                Info << "    resITime = " << resITime << endl;
                                Info << "    resUserCACorr = " << resUserCACorr << endl;
                                Info << "    lastSnappyTime = " << lastSnappyTime << endl;
                                Info << "    lastSnappyTime = " << lastSnappyTime << endl;
                                Info << "    lastSnappyTime+0.001 = " << lastSnappyTime+0.001 << endl;
                                Info << "    lastSnappyTime-0.001 = " << lastSnappyTime-0.001 << endl;
                            }
                            
                            //- Check if the snappyDict has been already defined at the same angle, shifted of:
                            //  -) n*720 for 4-strokes engines
                            //  -) n*360 for 2-strokes engines
                            
                            if
                            (
                                (resUserCACorr < (lastSnappyTime+0.001))
                                &&
                                (resUserCACorr > (lastSnappyTime-0.001))
                            )
                            {
                                Info << "    ---> Dictionary: " << diread->d_name 
                                    << " not considered because defined at the same CA of dictionary " << userDefSnappyDict << nl << endl;
                            }
                            
                            
                            //- Select the latest snappyDict between those available, if "iTime" is greater or equal than "userCACorr"
                            
                            word origSnappyName = "snappyDict_"+currPhaseName+"_"+stringUserCA;
                            
                            if
                            (
                                (resITime >= resUserCACorr)
                                &&
                                (resUserCACorr > lastSnappyTime)
                            )
                            {
                                //- Correct snappyDict name specified by the user if necessary
                                                            
                                if
                                (
                                    (userCACorr > userCA)
                                    ||
                                    (userCACorr < userCA)
                                )
                                {                        
                                    word newSnappyName = "snappyDict_"+currPhaseName+"_"+stringUserCACorr;
                                    
                                    cmd = "mv "+pathForSnappyDicts+origSnappyName+" ";
                                    cmd += pathForSnappyDicts+newSnappyName;
                                    systemc(cmd,debug,writeOnlyCommands);                                    
                                                                   
                                    userDefSnappyDict = newSnappyName;  
                                    userDefSnappyTime = stringUserCACorr;
                                }
                                else
                                {
                                    userDefSnappyDict = origSnappyName;
                                    userDefSnappyTime = stringUserCA;                 
                                }
                                
                                lastSnappyTime = resUserCACorr;
                            }
                        }
                        else
                        {
                            Info << "    ---> Dictionary: " << diread->d_name << " not considered because " << userCA 
                                << " [CAD] is outside the " << currPhaseName << " phase interval" << nl << endl;
                        }
                    }
                    else
                    {
                        Info << "    ---> Dictionary: " << diread->d_name << " not considered because ends without a number." << nl << endl;
                    }
                }
            }
        }
        
    }
    closedir (dir);
} 
else 
{
    perror ("opendir");
    return EXIT_FAILURE;
}

Info << "    ---> User defined snappyDict: " << userDefSnappyDict << endl;


