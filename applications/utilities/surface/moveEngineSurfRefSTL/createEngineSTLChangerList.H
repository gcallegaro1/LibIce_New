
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



//- Read list of STL surfaces to move and initialize all lists
Istream& isSurfEntryList(engineGeometryDict.lookup("refinementFeatures"));
PtrList<entry> surfEntryList(isSurfEntryList);
surfEntryList.setSize(surfEntryList.size());


//- Create original triSurface files list
List<triSurface> originalSurfSTLList(surfEntryList.size());

//- Create modifed triSurface file names list
List<fileName> modifiedFileNameList(surfEntryList.size());

//- Create STL surfaces names list
List<word> engineSurfRefSTLNameList(surfEntryList.size());

//- Create pointer list of engineSTLChanger objects
PtrList<engineSTLChanger> engineSurfRefSTLList(surfEntryList.size());

Info << "--------------------------------" << endl;
Info << "    Start generation of engineSTLChanger list " << nl << endl;
Info << "    --------------------------------" << endl;

forAll(engineSurfRefSTLList, surfI)
{
    //- Store STL surface name
    engineSurfRefSTLNameList[surfI] = surfEntryList[surfI].keyword();
    
    
    Info << "    --> Creating user-defined STL surface n." << surfI 
         << " called '" << engineSurfRefSTLNameList[surfI] << "' <-- " << nl << endl; 
         
          
    //- Create and store the original triSurface file 
    //  (named as its own dictionary) and its modified file name
    fileName originalFileName = originalSurfPath+"/"+surfEntryList[surfI].keyword()+".stl";
    fileName modifiedFileName = modifiedSurfPath+"/"+surfEntryList[surfI].keyword()+".stl";
    
    triSurface originalEngineSTL(originalFileName);
    originalSurfSTLList[surfI] = originalEngineSTL;
    
    modifiedFileNameList[surfI] = modifiedFileName;
    

    Info << "    Reading : " << originalFileName << nl << endl;
    
        
    //- Read refinement surface file features and create
    //  its own engineSTLChanger object to handle 
    //  any type of engine motion
    engineSurfRefSTLList.set
    (
        surfI,
        new engineSTLChanger
        (
            args.rootPath(),
            args.caseName(),
            "constant",
            "system",
            surfEntryList[surfI].dict(),
	        originalSurfSTLList[surfI],
            cycleDuration
        )
    );
    
    Info << "    --------------------------------" << endl;
}

Info << "    Completed generation of engineSTLChanger list " << nl << endl;            

