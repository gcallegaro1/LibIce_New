// **** Syncronize the mesh of each cycle to initialize (if needed)

forAll(updateMeshes, cycleI)
{
    if(updateMeshes[cycleI])
    {
        Info<< "--------------------------------" << endl;
        Info << tab << "Syncronizing mesh for '" 
                    << cyclesNames[cycleI]
                    << "' with mesh in folder '" 
                    << cyclesMeshFolders[cycleI]
                    << "'" << endl;
        
        //- If cycleI folder does not exists, create it!
        bool cycleIDirExists = dirExist(cyclesNames[cycleI]);
        
        if(!cycleIDirExists)
        {
            Info << nl << tab << "--> Directory '" << cyclesNames[cycleI] 
                        << "' does not exist: creating the directory." << endl;

            string createCycleIDir = "mkdir "+cyclesNames[cycleI];
            label iRun0 = runCommand(createCycleIDir, test);

            if(iRun0 != 0)
            {
                Info << "Error running\n" << createCycleIDir << "\nAborted" << endl;
                return 1;
            }
        }
    
    
        
        //- Syncronize mesh
        Info << nl << tab << "---> Syncronizing the mesh" << endl;
        
        word rsyncOpt = "-Pavzq";
        
        if(debug)
        {
            rsyncOpt = "-Pavz";
        }
        
        
        //- Define path for source mesh
        word pathForMesh = cyclesMeshFolders[cycleI]+"/"; //It must end with "/"
        const char *pathForMeshChar = (pathForMesh).c_str();
        
        
        //- Define list of syncronized meshes
        List< DynamicList<word> > syncrMeshesTypeI(meshTypesPrefix.size());
    
    
        //- Loop over all available mesh types
        forAll(meshTypesPrefix, meshTypeI)
        {
            //- Store prefix of typeI mesh  
            word meshName = meshTypesPrefix[meshTypeI];


            //- Syncronize all directories starting with "meshName" prefix
            label meshNameSize = meshName.size();

            DIR *dir; 
            struct dirent *diread;


            if ((dir = opendir(pathForMeshChar)) != nullptr) 
            {
                while ((diread = readdir(dir)) != nullptr) 
                {
                    if(debug)
                    {
                        Info << "    foundFile in " << pathForMesh << ": " << diread->d_name << endl;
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
                        //- Get the mesh time value
                        char* pEnd;
                        std::string stringMeshTime;
                        scalar meshTime = 0; 
                        
                        //- Choose among different mesh writing
                        
                        std::size_t foundAngAfterLine = stringMeshName.find("_");
                        
                        if (foundAngAfterLine!=std::string::npos)
                        {
                            //- Case where angle is after "_"
                            
                            foundAngAfterLine += 1;
                        
                            stringMeshTime = stringMeshName.substr(foundAngAfterLine);
                            
                            if(debug)
                            {
                                Info << "    After foundAngAfterLine = " << foundAngAfterLine << " : std::string::npos = " << std::string::npos << endl;
                            }
                        }
                        else
                        {
                            //- Case where angle is after meshPrefix with zeros in front
                            
                            //---> First, extract meshTime as string
                        
                            std::size_t meshTimeIndex = foundMeshNamePrefix;
                            
                            meshTimeIndex += meshNameSize;
                            
                            stringMeshTime = stringMeshName.substr(meshTimeIndex);
                            
                                       
                            //---> Then, remove zeros in front of stringMeshTime
                            
                            stringMeshTime.erase(0, stringMeshTime.find_first_not_of('0'));
                            
                            if(debug)
                            {
                                Info << "    After meshTimeIndex = " << meshTimeIndex << " : std::string::npos = " << std::string::npos << endl;
                            }
                        }
                        
                        //---> Convert stringMeshTime to scalar
                        meshTime = strtod(stringMeshTime.c_str(),&pEnd); 
                        
                        if(debug)
                        {
                            Info << "    stringMeshTime as string = " << stringMeshTime << endl;
                            Info << "    stringMeshTime as scalar = " << meshTime << endl;
                        }
                        
                        
                        //- Finally, syncronize current mesh
                        word currMeshName = stringMeshName;
                        scalar currMeshTime = meshTime;
                        
                        string syncrMeshI = "rsync "+rsyncOpt+" "+cyclesMeshFolders[cycleI]+"/"+currMeshName;
                        syncrMeshI += " --exclude constant/triSurface";
                        syncrMeshI += " --exclude constant/extendedFeatureEdgeMesh";
                        syncrMeshI += " --exclude "+Foam::name(currMeshTime)+"/*";
                        syncrMeshI += " --exclude *.log";
                        syncrMeshI += " "+cyclesNames[cycleI];
                        
                        label iRunI = runCommand(syncrMeshI, test);
                        
                        
                        //- Update syncronized meshes list
                        syncrMeshesTypeI[meshTypeI].append(currMeshName);          
                    }
                    
                }
                closedir (dir);
            } 
            else 
            {
                perror ("opendir");
                return EXIT_FAILURE;
            }

        }
        
        
        //- Info and removal of no more existing meshes
        
        label totSyncMeshCase = syncrMeshesTypeI[0].size();
        label totSyncMeshClosedExhaust = syncrMeshesTypeI[1].size();
        label totSyncMeshClosedIntake = syncrMeshesTypeI[2].size();
        
        Info << nl << tab << "---> Syncronized:" << endl;
        Info << tab << tab << "n." << totSyncMeshCase << " of type '" << meshTypesPrefix[0] << "'" << endl;
        Info << tab << tab << "n." << totSyncMeshClosedExhaust << " of type '" << meshTypesPrefix[1] << "'" << endl;
        Info << tab << tab << "n." << totSyncMeshClosedIntake << " of type '" << meshTypesPrefix[2] << "'" << endl;

        
        //- Define path for target mesh
        word pathForTargetMesh = cyclesNames[cycleI]+"/"; //It must end with "/"
        const char *pathForTargetMeshChar = (pathForTargetMesh).c_str();
        
        
        //- Loop over all available mesh types in current cycle folder, checking has NOT BEEN SYNCRONIZED
        //  If not ---> remove it!
        forAll(meshTypesPrefix, meshTypeI)
        {
            //- Store prefix of typeI mesh  
            word meshName = meshTypesPrefix[meshTypeI];


            //- Check if all directories starting with "meshName" prefix have been syncronized
            label meshNameSize = meshName.size();

            DIR *dir; 
            struct dirent *diread;


            if ((dir = opendir(pathForTargetMeshChar)) != nullptr) 
            {
                while ((diread = readdir(dir)) != nullptr) 
                {
                    if(debug)
                    {
                        Info << "    foundFile in " << pathForTargetMesh << ": " << diread->d_name << endl;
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
                        word currMeshName = stringMeshName;                       
                        bool syncrCurrMesh = false;
                        
                        
                        //- Check is previously syncronized
                        forAll(syncrMeshesTypeI[meshTypeI], syncrMeshI)
                        {
                            word prevSyncrMeshI = syncrMeshesTypeI[meshTypeI][syncrMeshI];
                            
                            if(currMeshName == prevSyncrMeshI)
                            {
                                //- This mesh has been previously syncr -> exit
                                syncrCurrMesh = true;
                                break;
                            }
                        }
                        
                        
                        //- This mesh has NOT been previously syncr -> remove it!
                        if(!syncrCurrMesh)
                        {
                            Info << nl << tab << "---> Mesh called '" 
                                        << currMeshName 
                                        << "' has not been previously syncronized, therefore it is going to be removed." << endl;
                            
                            string removeMeshI = "rm -rf "+cyclesNames[cycleI]+"/"+currMeshName;
                            label iRunI = runCommand(removeMeshI, test);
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

        }

    }
}
 
  

