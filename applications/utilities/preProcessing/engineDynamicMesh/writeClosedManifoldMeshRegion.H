// ****  Write region name of current closed manifold.
Info<< "    Writing region name of current closed manifold" << endl;

{   
    //- Initialize sub-region name, according to closed manifold name
    word meshSubRegion = "none";
    
    if(closedManIMeshName == "closedExhaust")
    {
        meshSubRegion = "exhaust";
    }
    else if(closedManIMeshName == "closedIntake")
    {
        meshSubRegion = "intake";
    }
    else
    {
        FatalErrorIn("writeClosedManifoldMeshRegion.H") << endl
                << "Not handled closed manifold type called '" << closedManIMeshName << "'!" << endl
                << exit(FatalError);
    }



    //- Define currManifoldMeshSubRegion.txt file for detecting and writing current mesh sub-region
    Info<< tab << "---> Creating currManifoldMeshSubRegion.txt file for storing current mesh sub-region" << endl;

    std::fstream currSubRegFile;
    currSubRegFile.open ("currManifoldMeshSubRegion.txt",std::fstream::out | std::fstream::trunc);
    currSubRegFile << meshSubRegion << "\n" ;
    currSubRegFile.close();
    
    
    //- Copy currManifoldMeshSubRegion.txt file inside dynamic mesh folder
    cmd = "cp currManifoldMeshSubRegion.txt";
    cmd += " "+lastClosedManIMeshConstantFolder+"/"+meshSubRegionsFileName;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
    
    
    //- Remove currManifoldMeshSubRegion.txt file
    cmd = "rm -rf currManifoldMeshSubRegion.txt";
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
}
