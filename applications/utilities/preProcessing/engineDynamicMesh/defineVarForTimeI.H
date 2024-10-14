// **** Define variables varying over different times

//- Detect if mesh deformation is not good (endTime == startTime)
bool validMeshDuration = true;    

//- Detect if iTime is an instant where the mesh has to be generate (e.g. IVO, IVC, etc.), hence we
//  cannot try to modify the mesh generation startTime.
bool notModifiableMeshStartTime = false;

//- Define file to allow:
//  1) STL generation at iTime (if NOT under meshTest)
//  2) Detect maximum mesh validity (if mesh deformation is used)
if(!meshTest)
{
    // init file for the first .stl creation ----> TO MOVE after time definition! (especially for meshTest)
    Info << "Creating moveOutput.txt file" << nl << endl;

    std::fstream moveFile;
    moveFile.open ("moveOutput.txt",std::fstream::out | std::fstream::trunc);
    moveFile << iTime <<" " << "\n" ;
    moveFile.close();
}
