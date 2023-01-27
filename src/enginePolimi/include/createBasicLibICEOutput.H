#ifndef _globalPath

    //fileName path = args.globalCaseName();
    fileName path = args.rootPath()+"/"+args.globalCaseName();
    #define _globalPath

#endif

#ifdef _isEngineSolver
    word extension = ".Cyl";
#else
    word extension = ".Bomb";
#endif

dictionary LibICEOutput
(
    runTime.controlDict().subDict
    (
        "LibICEOutput"
    )
);

wordList scalarFieldsToAverageFromUser
(
    LibICEOutput.lookup
    (
        "fieldsToAverage"
    )
);

wordList scalarFieldsToIntegrate
(
    LibICEOutput.lookup
    (
        "fieldsToIntegrate"
    )
);


//- Avoid averaging of fields handeled by default by spark-ignition solvers
DynamicList<word> scalarFieldsToAverage;
label nScalarFieldsToAverage = 0;

forAll(scalarFieldsToAverageFromUser, curFile)
{
    if
    (
        scalarFieldsToAverageFromUser[curFile] == "p"
        ||
        scalarFieldsToAverageFromUser[curFile] == "k"
        ||
        scalarFieldsToAverageFromUser[curFile] == "epsilon"
        ||
        scalarFieldsToAverageFromUser[curFile] == "T"       
        ||
        scalarFieldsToAverageFromUser[curFile] == "Tu"
    )
    {
        #ifndef _sparkIgnitionModel
            scalarFieldsToAverage.append(scalarFieldsToAverageFromUser[curFile]);
            nScalarFieldsToAverage++;        
        #endif
    }
    else
    {
        scalarFieldsToAverage.append(scalarFieldsToAverageFromUser[curFile]);
        nScalarFieldsToAverage++;
    }
}

scalarFieldsToAverage.setSize(nScalarFieldsToAverage);
    
// *  *  *  *  *  //

    
PtrList<OFstream> averageScalarFiles(scalarFieldsToAverage.size());

forAll(scalarFieldsToAverage, curFile)
{
    if(scalarFieldsToAverage[curFile] == "T")
    {
        averageScalarFiles.set
        (
            curFile,
            new OFstream(path+"/t"+extension)
        );
    }
    else
    {
        averageScalarFiles.set
        (
            curFile,
            new OFstream(path+"/"+scalarFieldsToAverage[curFile]+extension)
        );
    }
}


PtrList<OFstream> integratedScalarFiles(scalarFieldsToIntegrate.size());

forAll(scalarFieldsToIntegrate, curFile)
{
    integratedScalarFiles.set
    (
        curFile,
        new OFstream(path+"/"+scalarFieldsToIntegrate[curFile]+"Integral"+extension)
    );
}

OFstream massBalOut(path/"massBal"+extension);
OFstream cylVolOut(path/"vol"+extension);

OFstream CoNumOut(path/"CoNum"+extension);

OFstream fuelMassOut(path/"fuel"+extension);

Info << "averageScalarFiles SIZE = " << averageScalarFiles.size() << endl;
Info << "integratedScalarFiles SIZE = " << integratedScalarFiles.size() << endl;

scalar angleOfSector = 0;
scalar nSectors = 1;

bool foundCyclics = false;

forAll(mesh.boundary(), patchi)
{
    if(!foundCyclics && (isA<cyclicFvPatch>(mesh.boundary()[patchi]) && !isA<cyclicFvPatch>(mesh.boundary()[patchi])))
    {
        foundCyclics = true;
        if(mesh.boundary()[patchi].size() > 0)
        {
            vector n = mesh.boundary()[patchi].Sf()[0];
            n /= mag(n);
            angleOfSector = 2.0 * ::acos(mag(n.y()));
        }
    }
    if(!foundCyclics &&  (isA<cyclicFvPatch>(mesh.boundary()[patchi]) && !isA<cyclicFvPatch>(mesh.boundary()[patchi])))
    {
        foundCyclics = true;
        if(mesh.boundary()[patchi].size() > 0)
        {
            vector n = mesh.boundary()[patchi].Sf()[0];
            n /= mag(n);
            angleOfSector = 2.0 * ::acos(mag(n.y()));
        }
    }
}

forAll(mesh.boundary(), patchi)
{
    if(!foundCyclics && isA<wedgeFvPatch>(mesh.boundary()[patchi]))
    {
        foundCyclics = true;
        if(mesh.boundary()[patchi].size() > 0)
        {
            vector n = mesh.boundary()[patchi].Sf()[0];
            n /= mag(n);
            angleOfSector = 2.0 * ::acos(mag(n.y()));
        }
    }
}

reduce(foundCyclics, orOp<bool>());

if(!foundCyclics)
{
    angleOfSector = 2.0*constant::mathematical::pi;
}

reduce(angleOfSector, maxOp<scalar>());

#ifdef _isEngineSolver

    if(runTime.engineDict().found("angleOfSector"))
    {
        angleOfSector = readScalar(runTime.engineDict().lookup("angleOfSector"));
        angleOfSector *= constant::mathematical::pi/180.0;
    }

#endif

Info << "Computed angle of sector is = " << 180.0 * angleOfSector / constant::mathematical::pi << endl;

nSectors = 2.0 * constant::mathematical::pi / angleOfSector;

Info << "Mesh represents 1/" << nSectors << " of the combustion chamber" << endl;

Switch writeFullCylinderData(true);

#ifdef _isEngineSolver

    if(runTime.engineDict().found("writeFullCylinderData"))
    {
        writeFullCylinderData = Switch(runTime.engineDict().lookup("writeFullCylinderData"));
    }
    if(!writeFullCylinderData)
    {
       nSectors = 1;
    }

#endif

bool firstWriteBasicLibICEOutput = true;

