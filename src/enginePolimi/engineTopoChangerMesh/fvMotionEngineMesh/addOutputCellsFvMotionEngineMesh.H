    {
        word cylinderOutputName(engTime().engineDict().lookup("cylinderSetName"));

        IOobject outputHeader
        (
            cylinderOutputName,
            time().constant()+"/polyMesh/sets/",
            *this,
            IOobject::MUST_READ
        );

        //if(!outputHeader.headerOk())
        if(!outputHeader.typeHeaderOk<cellSet>(true))        
        {
            WarningIn
            (
                "fvMotionEngineMesh::addZonesAndModifiers()"
            )   << "faceSet called " << cylinderOutputName
                << " does not exist. Continuing mesh motion without cylinder output cells" << endl;

        cz.append
        (
          new cellZone
          (
                "cylinderOutputCells",
                labelList(0),
                nCellZones,
                cellZones()
          )
      );

      nCellZones++;


        }
        else
    {

        cellSet outputCellSet(*this, cylinderOutputName);

        labelList outputCellSetList = outputCellSet.toc();

        cz.append
        (
          new cellZone
          (
                "cylinderOutputCells",
                outputCellSetList,
                nCellZones,
                cellZones()
          )
      );

      nCellZones++;
    }
}


//Add all zones in which the user would like to have outputs

if(engTime().engineDict().found("userOutputCellSetsNames"))
{
    wordList userDefOutputNames(engTime().engineDict().lookup("userOutputCellSetsNames"));

    forAll(userDefOutputNames, cellSetI)
    {    
        IOobject outputHeader
        (
            userDefOutputNames[cellSetI],
            time().constant()+"/polyMesh/sets/",
            *this,
            IOobject::MUST_READ
        );


        if(!outputHeader.typeHeaderOk<cellSet>(true))        
        {
            WarningIn
            (
                "fvMotionEngineMesh::addMeshZones()"
            )   << "cellSet called " << userDefOutputNames[cellSetI]
                << " does not exist. Continuing mesh motion without " << userDefOutputNames[cellSetI]
                << " output cells" << endl;
        }
        else
        {
            cellSet outputCellSet(*this, userDefOutputNames[cellSetI]);

            labelList outputCellSetList = outputCellSet.toc();

            cz.append
            (
                new cellZone
                (
                    userDefOutputNames[cellSetI]+"OutputCells",
                    outputCellSetList,
                    nCellZones,
                    cellZones()
                )
            );

            nCellZones++;
        }
    }
}

