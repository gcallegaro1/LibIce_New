// ****  Read mesh sub-region names that are meshed together but which could be also handled separately.

// WARNING! ---> Define outside this header file:
// 1) "meshName", to access to the mesh folder (e.g. "case0124.5")
// 2) "meshSubRegionsFileName", to access to the file including the mesh sub-regions.
// 3) "pathForMesh", to define the path for the mesh reading.

//- Get current mesh sub-regions
DynamicList<word> currMeshSubRegions(0);

{
    //- Read last mesh max duration
    std::ifstream fileWithSubRegions(pathForMesh+meshName+"/constant/"+meshSubRegionsFileName);
    std::string lineRead;   

    while (std::getline(fileWithSubRegions,lineRead))
    {
        word subRegionI = lineRead.c_str();
        
        if
        (   
            subRegionI == "cylinder"
            ||
            subRegionI == "exhaust"
            ||
            subRegionI == "intake"  
        )
        {
            subRegionI = subRegionI+"Cells";
        }

        currMeshSubRegions.append(subRegionI);
    }
    
    if(debug)
    {
        Info << "    ---> The mesh called '" << meshName << "' at path '" << pathForMesh << "' has the following sub-regions: " << currMeshSubRegions << endl;
    }

}
