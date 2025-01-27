
//- Read engineGeometry dictionary

const fileName engGeomDictFileName = args.rootPath()+"/"+args.caseName()+"/constant/engineGeometry";

IFstream engGeomDictFile(engGeomDictFileName);

if (!engGeomDictFile.good())
{
    FatalErrorIn(args.executable())
        << "Cannot read file " << engGeomDictFileName
        << exit(FatalError);
}

dictionary engineGeometryDict(engGeomDictFile);
    

//- Create engineSTLChanger object 
//  to handle the engine STL surface
engineSTLChanger engineSTL
(
    args.rootPath(),
    args.caseName(),
    "constant",
    "system",
    engineGeometryDict,
	originalEngineSTL,
    cycleDuration
);
