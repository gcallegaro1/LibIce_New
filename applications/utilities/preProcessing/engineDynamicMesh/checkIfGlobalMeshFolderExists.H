// **** CHECK if global mesh folder called "globalMeshPrefix" already exists

{
    bool globalDirExists = dirExist(globalMeshPrefix);
                    
    if(globalDirExists)
    {
        Info<< "--------------------------------" << endl;
        Info<< tab << "Directory " << globalMeshPrefix << " ALREADY exists!" << endl;       
    }
    else
    {
        Info<< "--------------------------------" << endl;
        Info<< tab << "Directory " << globalMeshPrefix << " DOES NOT exists!" << endl;
        
        Info<< tab << "---> Creating " << globalMeshPrefix << endl;
        
        cmd = "mkdir "+globalMeshPrefix;
        Info << "cmd = " << cmd << endl;
        systemc(cmd);
    }
}
