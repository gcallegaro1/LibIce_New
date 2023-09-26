// **** Create the TEST MESH

Info<< "--------------------------------" << endl;
Info<< "    Running mergeMeshes utility to merge the mesh with the portsMesh" << endl;
Info<< "--------------------------------" << endl;

//- Run mergeMeshes on latest meshes (both meshTest and portsMeshTest)
cmd = "mergeMeshes "+caseName;
cmd += " "+lastPortsMeshName;
cmd += " > "+caseName+"/mergeMeshes.log";
systemc(cmd,debug,writeOnlyCommands);
