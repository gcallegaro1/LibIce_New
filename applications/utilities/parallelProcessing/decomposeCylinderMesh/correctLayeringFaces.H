
const label PLFid = mesh.faceZones().findZoneID(pistonLayerFacesName);

if(PLFid > -1)
{
    Info<< "Face zone " << pistonLayerFacesName << " found." << endl;
    Info<< "Reallocating cell processor adressing" << endl;
    
    const faceZone& pistonLayerFaces = mesh.faceZones()[PLFid];
    
    word timeName = runTime.constant();
    if (getEngineCylinderDecomposition)
    {
        timeName = runTime.timeName();
    }
    
    labelIOList processorIndexes
    (
        IOobject
        (
            "engineCylinderDecomposition",
            timeName,
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        )
    );
    scalarList processorIndexesOld(processorIndexes);
    
    // Constructing engine piston
    IOdictionary engineGeometry
    (
        IOobject
        (
            "engineGeometry",
         runTime.constant(),
         mesh,
         IOobject::MUST_READ,
         IOobject::NO_WRITE
        )
    );
    const enginePiston piston{mesh,engineGeometry.subDict("piston")};
    
    // Construct columns:
    DynamicList< autoPtr<cellColumn> > columns{};
    
    forAll(pistonLayerFaces, ii)
    {
        //Create column
        label facei{pistonLayerFaces[ii]};
        columns.append(autoPtr<cellColumn>(new cellColumn(facei, mesh, piston)));
        
        //Check if the cells are of same processor
        columns[ii]->correctProcID(processorIndexes);
    }
    
    //Create lists of non prismatic cells below and above:
    List<std::tuple<label, labelList> > notPrismCellsBelow{0};
    List<std::tuple<label, labelList> > notPrismCellsAbove{0};
    
    volScalarField cellsAbove
    (
        IOobject
        (
            "cellsAbove",
         runTime.timeName(),
         mesh,
         IOobject::NO_READ,
         IOobject::NO_WRITE
        ),
     mesh,
     dimensionedScalar("zero", dimensionSet(0, 0, 0, 0, 0), 0.0),
     zeroGradientFvPatchScalarField::typeName
    );
    
    volScalarField cellsBelow
    (
        IOobject
        (
            "cellsBelow",
         runTime.timeName(),
         mesh,
         IOobject::NO_READ,
         IOobject::NO_WRITE
        ),
     mesh,
     dimensionedScalar("zero", dimensionSet(0, 0, 0, 0, 0), 0.0),
     zeroGradientFvPatchScalarField::typeName
    );
    
    volScalarField cellsInside
    (
        IOobject
        (
            "cellsInside",
         runTime.timeName(),
         mesh,
         IOobject::NO_READ,
         IOobject::NO_WRITE
        ),
     mesh,
     dimensionedScalar("zero", dimensionSet(0, 0, 0, 0, 0), 0.0),
     zeroGradientFvPatchScalarField::typeName
    );
    
    forAll(columns, ii)
    {
        forAll(columns[ii]->cells(), jj)
        {
            label celli = columns[ii]->cells()[jj];
            cellsInside[celli] = 1.;
        }
        
        cellsBelow[columns[ii]->cellBelowLabel()] = 1.;
        
        if (columns[ii]->cellAboveLabel() > -1)
        {
            cellsAbove[columns[ii]->cellAboveLabel()] = 1.;
        }
        
        if (!columns[ii]->prismaticCellBelow())
        {
            //Check for multiple istances
            bool found{false};
            if (notPrismCellsBelow.size() > 0)
            {
                forAll(notPrismCellsBelow, jj)
                {
                    if (columns[ii]->cellBelowLabel() == std::get<0>(notPrismCellsBelow[jj]) )
                    {
                        std::get<1>(notPrismCellsBelow[jj]).append(ii);
                        found = true;
                        break;
                    }
                }
            }
            
            if (!found)
            {
                notPrismCellsBelow.append
                (
                    std::tuple<label, labelList>
                    (
                        columns[ii]->cellBelowLabel(),
                        labelList(1, ii)
                    )
                );
            }
        }
        
        if (!columns[ii]->prismaticCellAbove())
        {
            //Check for multiple istances
            bool found{false};
            if (notPrismCellsAbove.size() > 0)
            {
                forAll(notPrismCellsAbove, jj)
                {
                    if (columns[ii]->cellAboveLabel() == std::get<0>(notPrismCellsAbove[jj]) )
                    {
                        std::get<1>(notPrismCellsAbove[jj]).append(ii);
                        found = true;
                        break;
                    }
                }
            }
            
            if (!found)
            {
                notPrismCellsAbove.append
                (
                    std::tuple<label, labelList>
                    (
                        columns[ii]->cellAboveLabel(),
                        labelList(1, ii)
                    )
                );
            }
        }
    }
    
    //Check which are associated to columns with different processors:
    scalar countBelow{0};
    scalar countAbove{0};
    
    forAll(notPrismCellsBelow, ii)
    {
        label proc = -1;
        //Loop over columns
        forAll(std::get<1>(notPrismCellsBelow[ii]), jj)
        {
            label columnID = std::get<1>(notPrismCellsBelow[ii])[jj];
            label procID = columns[columnID]->procID();
            if (proc < 0)
            {
                proc = procID;
            }
            
            columns[columnID]->setProcID(processorIndexes, proc);
        }
    }
    
    forAll(notPrismCellsAbove, ii)
    {
        //Loop over columns
        label proc = -1;
        forAll(std::get<1>(notPrismCellsAbove[ii]), jj)
        {
            label columnID = std::get<1>(notPrismCellsAbove[ii])[jj];
            label procID = columns[columnID]->procID();
            if (proc < 0)
            {
                proc = procID;
            }
            
            columns[columnID]->setProcID(processorIndexes, proc);
        }
    }
    
    //Count reallocated cells:
    scalar realloc{0.};
    forAll(processorIndexes, celli)
    {
        if (processorIndexes[celli] != processorIndexesOld[celli])
        {
            realloc ++;
        }
    }
    
    Info << "Reallocated "<< realloc << " cells." << endl;
    
    volScalarField processorIndexing
    (
        IOobject
        (
            "processorIndexing",
            timeName,
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
     mesh,
     dimensionedScalar("zero", dimensionSet(0, 0, 0, 0, 0), 0.0),
     zeroGradientFvPatchScalarField::typeName
    );
    
    forAll(processorIndexes, celli)
    {
        processorIndexing[celli] = processorIndexes[celli];
    }
    
    processorIndexes.write();
    processorIndexing.write();
}
else
{
    Info<< "Face zone " << pistonLayerFacesName << " NOT found." << endl;
}

