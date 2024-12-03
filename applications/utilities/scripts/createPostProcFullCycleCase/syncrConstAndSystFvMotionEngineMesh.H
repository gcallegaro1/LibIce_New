// **** Define files and dicts necessary for the dynamic mesh post-processing


// * * "constant" folder

//- Create list of files to syncronize inside "constant" folder
//  and their source paths.
constantFoldFilesNames.append("engineGeometry");
constantFoldFilesSourcePaths.append("constant");

constantFoldFilesNames.append("exhaustValveLift");
constantFoldFilesSourcePaths.append("init/constant");

constantFoldFilesNames.append("fvOptions");
constantFoldFilesSourcePaths.append("init/constant");

constantFoldFilesNames.append("intakeValveLift");
constantFoldFilesSourcePaths.append("init/constant");


//- Create list of prefixes (multiple files) to syncronize inside "constant" folder
//  and their source paths.
constantFoldPrefixes.append("injectorLift");
constantFoldPrefixesSourcePaths.append("init/constant");





// * * "constant/include" folder

//- Create list of files to syncronize inside "constant/include" folder
//  and their source paths.
constantIncludeFoldFilesNames.append("engineGeometryBasic");
constantIncludeFoldFilesSourcePaths.append("constant/include");

constantIncludeFoldFilesNames.append("fvOptionsLimitU");
constantIncludeFoldFilesSourcePaths.append("constant/include");

constantIncludeFoldFilesNames.append("engineTopoChangerMeshDicts");
constantIncludeFoldFilesSourcePaths.append("init/constant/include");

constantIncludeFoldFilesNames.append("engineTopoChangerMesh");
constantIncludeFoldFilesSourcePaths.append("constant/include/engineTopoChangerMeshDicts/"+word(dynamicMeshApproachName[currDynamicMesh]));







// * * "system" folder

//- Create list of files to syncronize inside "system" folder
//  and their source paths.
systemFoldFilesNames.append("controlDict");
systemFoldFilesSourcePaths.append("system/include");

systemFoldFilesNames.append("functionObjects");
systemFoldFilesSourcePaths.append("system");

systemFoldFilesNames.append("decomposeParDict");
systemFoldFilesSourcePaths.append("init/system");

systemFoldFilesNames.append("fvSchemes");
systemFoldFilesSourcePaths.append("init/system");

systemFoldFilesNames.append("fvSolution");
systemFoldFilesSourcePaths.append("init/system");

systemFoldFilesNames.append("meshControl");
systemFoldFilesSourcePaths.append("init/system");

systemFoldFilesNames.append("numberOfProcessors");
systemFoldFilesSourcePaths.append("init/system");


