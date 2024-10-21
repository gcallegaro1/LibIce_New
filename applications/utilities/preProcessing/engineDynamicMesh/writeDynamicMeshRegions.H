// ****  Write mesh sub-region names that are now meshed together but which could be also handled separately.
Info<< "---> Writing mesh sub-regions that can be handeled separately" << endl;

{   
    //- Initialize sub-regions name which can be meshed separately
    wordList meshSubRegionList(3);
    meshSubRegionList[0] = "cylinder";
    meshSubRegionList[1] = "exhaust";
    meshSubRegionList[2] = "intake";

    //- Get current mesh sub-regions
    DynamicList<word> currMeshSubRegions(0);
    
    //- "cylinder" sub-region is here ALWAYS present.
    currMeshSubRegions.append(meshSubRegionList[0]);
    
    switch (currentPhase)
    {
        case INTAKE:
            {
                //- "cylinder"+"intake"
                currMeshSubRegions.append(meshSubRegionList[2]);
                break;
            }
        case EXHAUST:
            {
                //- "cylinder"+"exhaust"
                currMeshSubRegions.append(meshSubRegionList[1]);
                break;
            }
        case OVERLAP:
            {
                //- "cylinder"+"exhaust"+"intake"
                currMeshSubRegions.append(meshSubRegionList[1]);
                currMeshSubRegions.append(meshSubRegionList[2]);
                break;
            }
        case NO_OVERLAP:
            {
                //- "cylinder" only
                break;
            }
        case COMPRESSION:
            {
                //- "cylinder" only
                break;
            }
        default:
            FatalErrorIn("writeDynamicMeshRegions.H") << endl
                << "Not defined engine phase!" << endl
                << exit(FatalError);
    }
    
    
    //- Add additional cellSets that need to be mapped, if present
    if(additionalMeshSubRegions.size() > 0)
    {
        forAll(additionalMeshSubRegions, subRegI)
        {
            currMeshSubRegions.append(additionalMeshSubRegions[subRegI]); 
        }
    }



    //- Define currMeshSubRegions.txt file for detecting current mesh sub-regions
    Info<< tab << "---> Creating currMeshSubRegions.txt file for storing current mesh sub-regions" << endl;

    std::fstream currSubRegFile;
    currSubRegFile.open ("currMeshSubRegions.txt",std::fstream::out | std::fstream::trunc);
    
    //- Write mesh sub-regions on different lines!
    forAll(currMeshSubRegions, meshRegI)
    {
        currSubRegFile << currMeshSubRegions[meshRegI] << "\n" ;    
    }
    
    currSubRegFile.close();
    
    
    //- Copy currMeshSubRegions.txt file inside dynamic mesh folder
    cmd = "cp currMeshSubRegions.txt";
    cmd += " "+caseConstantFolder+"/"+meshSubRegionsFileName;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
    
    
    //- Remove currMeshSubRegions.txt file
    cmd = "rm -rf currMeshSubRegions.txt";
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
}
