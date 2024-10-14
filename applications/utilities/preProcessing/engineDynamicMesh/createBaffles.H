// **** Create the faceSets to be copuled

Info<< "    ---> Changing patches names to be coupled on latest time mesh" << nl << endl;

//- Run createPatch to have the consistency with respect to cellMotionU
cmd = "createPatch -case "+caseName;
cmd += " -overwrite";
cmd += " -dict system/createPatchDictForBaffles";
cmd += " > "+caseName+"/ports_createPatchForBaffles.log";
Info << "cmd = " << cmd << endl;
systemc(cmd);


Info<< "    ---> Running topoSet on latest time mesh to create the faceZones to be coupled" << nl << endl;

//- Run topoSet
cmd = "topoSet -case "+caseName;
if(meshTest)
{
    //- Act on latest mesh ONLY if under mesh testing
    cmd += " -latestTime";
}
cmd += " -dict system/topoSetDict_faceZones";
cmd += " > "+caseName+"/ports_topoSet_faceZones.log";
Info << "cmd = " << cmd << endl;
systemc(cmd);


Info<< "    ---> Running createBaffles on latest time mesh to couple the liner with the ports" << nl << endl;
    
//- Run createBaffles
cmd = "createBaffles -case "+caseName;
cmd += " -overwrite";
cmd += " -dict system/createBafflesDict";
cmd += " > "+caseName+"/ports_createBaffles.log";
Info << "cmd = " << cmd << endl;
systemc(cmd);
