// **** Run createPatch
Info<< "---> Running createPatch utility to merge patches used for generating the mesh" << endl;

cmd = "createPatch";
if(!meshTest)
{
    //- Do not overwrite ONLY if under mesh testing
    cmd += " -overwrite";
}
cmd += " -case "+caseName;
cmd += " -dict system/createPatchDict";
cmd += " > "+caseName+"/createPatch.log";
Info << "cmd = " << cmd << endl;
systemc(cmd);
