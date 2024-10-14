// **** Run mergeMeshes with ports
Info<< "    Running mergeMeshes utility to merge the dynamic engine mesh with the portsMesh" << endl;

//- Run mergeMeshes
cmd = "mergeMeshes "+caseName;
cmd += " "+lastPortsMeshName;
if(!meshTest)
{
    //- Do not overwrite ONLY if under mesh testing
    //  to run mergeMeshes on latest meshes (both meshTest and portsMeshTest)
    cmd += " -overwrite";
}
cmd += " > "+caseName+"/mergeMeshes.log";
Info << "cmd = " << cmd << endl;
systemc(cmd);
