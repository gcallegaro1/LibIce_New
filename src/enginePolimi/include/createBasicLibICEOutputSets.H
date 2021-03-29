#ifndef _globalPath

    fileName path = args.globalCaseName();
    #define _globalPath

#endif

#ifdef _isEngineSolver
    word extensionSet = "Cyl.theta";
#else
    word extensionSet = "Bomb.t";
#endif

dictionary LibICEOutputSets
(
    runTime.controlDict().subDict
    (
        "LibICEOutputSets"
    )
);

word zoneName = LibICEOutputSets.lookup("outputZoneName");

label outputZoneIndex = mesh.cellZones().findZoneID(zoneName);

wordList scalarFieldsToAverageInSets
(
    LibICEOutputSets.lookup
    (
        "fieldsToAverageInSets"
    )
);

wordList scalarFieldsToIntegrateInSets
(
    LibICEOutputSets.lookup
    (
        "fieldsToIntegrateInSets"
    )
);

#ifdef _isEngineSolver
    word extensionSets = "Cyl.theta";
#else
    word extensionSets = "Bomb.t";
#endif


PtrList<OFstream> averageScalarFilesInSets(scalarFieldsToAverageInSets.size());

forAll(averageScalarFilesInSets, curFile)
{
    averageScalarFilesInSets.set(curFile, new OFstream(path+"/"+scalarFieldsToAverageInSets[curFile]+extensionSets));
}


PtrList<OFstream> integratedScalarFilesInSets(scalarFieldsToIntegrateInSets.size());

forAll(integratedScalarFilesInSets, curFile)
{
    integratedScalarFilesInSets.set(curFile, new OFstream(path+"/"+scalarFieldsToIntegrateInSets[curFile]+"Integral"+extensionSets));
}

OFstream massBalZone(path/"mass"+extensionSet);
OFstream cylVolZone(path/"v"+extensionSet);

OFstream fuelMassZone(path/"fuel"+extensionSet);


