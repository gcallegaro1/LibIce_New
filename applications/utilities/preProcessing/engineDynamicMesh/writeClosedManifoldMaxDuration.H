// **** Write max duration of created closedManifold mesh
Info<< "    Writing maximum duration of static mesh" << endl;

{   
    //- Get the maximum duration as "endTime" of the current engine phase.
    scalar endTime = -GREAT;
    scalar fTime = std::fmod(iTime, engineCycles.cycleDuration());
    word meshTypePrefix = closedManIMeshName;

    #include "calcEndTimeMeshDeformation.H"
    
    
    //- Define closedManMaxDur.txt file for detecting maximum mesh validity
    Info<< tab << "---> Creating closedManMaxDur.txt file for storing maximum mesh validity" << endl;

    std::fstream maxDurFile;
    maxDurFile.open ("closedManMaxDur.txt",std::fstream::out | std::fstream::trunc);
    maxDurFile << endTime <<" " << "\n" ;
    maxDurFile.close();
    
    
    //- Copy closedManMaxDur.txt file inside closedManifold mesh folder
    cmd = "cp closedManMaxDur.txt";
    cmd += " "+lastClosedManIMeshConstantFolder+"/"+meshDurationFileName;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
    
    
    //- Remove closedManMaxDur.txt file
    cmd = "rm -rf closedManMaxDur.txt";
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
}

    
