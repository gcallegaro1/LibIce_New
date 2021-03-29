
#ifndef _globalPath

    fileName path = args.globalCaseName();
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

wordList scalarFieldsToAverage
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

/*
PtrList<volScalarField> basicFieldsToAverage(scalarFieldsToAverage.size());
forAll(basicFieldsToAverage, filei)
{    
    Info << "searching for " << scalarFieldsToAverage[filei] << " in basic output for average" << endl;
    
    volScalarField& f = const_cast<volScalarField&>
    (mesh.lookupObject<volScalarField>(scalarFieldsToAverage[filei]));

    basicFieldsToAverage.set(filei, f);            
}
*/

PtrList<OFstream> integratedScalarFiles(scalarFieldsToIntegrate.size());

forAll(scalarFieldsToIntegrate, curFile)
{
    integratedScalarFiles.set
    (
        curFile, 
        new OFstream(path+"/"+scalarFieldsToIntegrate[curFile]+"Integral"+extension)
    );
}

/*
PtrList<volScalarField> basicFieldsToIntegrate(scalarFieldsToIntegrate.size());
forAll(basicFieldsToIntegrate, filei)
{    
    Info << "searching for " << scalarFieldsToIntegrate[filei] << " in basic output for integration" << endl;
    
    volScalarField& f = const_cast<volScalarField&>
    (mesh.lookupObject<volScalarField>(scalarFieldsToIntegrate[filei]));

    basicFieldsToIntegrate.set(filei, f);            
}
*/


OFstream massBalOut(path/"massBal"+extension);
OFstream cylVolOut(path/"vol"+extension);

OFstream CoNumOut(path/"CoNum"+extension);


OFstream fuelMassOut(path/"fuel"+extension);

Info << "averageScalarFiles SIZE = " << averageScalarFiles.size() << endl;


