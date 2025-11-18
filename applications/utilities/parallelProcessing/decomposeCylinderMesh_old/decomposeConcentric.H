
    volScalarField normRadius
    (
        IOobject
        (
            "normRadius",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimensionSet (0, 0, 0, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );



    Switch forceGeometricalDecomposition(false);

    if(decompositionDict.found("forceGeometricalDecomposition"))
    {
        forceGeometricalDecomposition = Switch(decompositionDict.lookup("forceGeometricalDecomposition"));
    }

    scalar distanceTol = 1e-3;
    if(decompositionDict.found("distanceTol"))
    {
        distanceTol = readScalar(decompositionDict.lookup("distanceTol"));
    }

    label nCyclics = 0;

    forAll(mesh.boundary(), patchI)
    {

        const polyPatch& pp = mesh.boundaryMesh()[patchI];

        if((isA<cyclicPolyPatch>(pp)||isA<cyclicAMIPolyPatch>(pp) ) && preserveCyclics)
        {
            nCyclics++;
        }

    }

    nCyclics /= 2;


    label nDomains = 0;

    forAll(cellZonesToDecompose, i)
    {
        if(mesh.cellZones().findZoneID(cellZonesToDecompose[i]) > -1)
        {
            nDomains++;
        }
    }

    nDomains++; // get the remainder of the cylinder

    dictionary zonesDecompositionDict
    (
        decompositionDict.subDict("cylinderZones")
    );

    labelList processorsPerZones(nDomains);

    forAll(cellZonesToDecompose, i)
    {
        processorsPerZones[i] = readLabel(zonesDecompositionDict.lookup(cellZonesToDecompose[i]));
    }

    label remainderCells = nSubDomains;
    if(preserveCyclics)
    {
        remainderCells -= 1;
    }
    if(zonesDecompositionDict.found("remainderCells"))
    {
        remainderCells = readLabel(zonesDecompositionDict.lookup("remainderCells"));
    }

    processorsPerZones[cellZonesToDecompose.size()] = remainderCells;

    if(sum(processorsPerZones) + nCyclics > nSubDomains)
    {
        FatalErrorIn(args.executable())
            <<  "Number of zones to be decomposed is higher than the available number of subdomains"
        << abort(FatalError);
    }

    // assume cylinder axis is z and passes through the point (0 0 0)

    pointField meshPoints = mesh.points();

    scalarField xCyl(meshPoints.component(vector::X));
    scalarField yCyl(meshPoints.component(vector::Y));

    scalarField radius = sqrt(sqr(xCyl) + sqr(yCyl));

    scalar maxRadius = max(radius);

    Info << "max radius = " << maxRadius << endl;

    labelList cellsToProc(mesh.C().size(), -1);

    boolList isInZone(mesh.C().size(), false);

    boolList cellsInPreservedPatches(mesh.C().size(), false);

    label nProc = 0;
    label curProc = 0;

    label nCellsInZones = 0;

    label nCellsInCyclics = 0;

    forAll(mesh.boundary(), patchI)
    {

        const polyPatch& pp = mesh.boundaryMesh()[patchI];
        if(preserveCyclics)
        {
            if(isA<cyclicPolyPatch>(pp) || isA<cyclicAMIPolyPatch>(pp))
            {
                const label ppStart = pp.start();
                for(label i = 0; i < pp.size(); i++)
                {
                    label globalIndex = ppStart + i;
                    label curCell = mesh.owner()[globalIndex];
                    cellsToProc[curCell] = curProc;
                    cellsInPreservedPatches[curCell] = true;
                    nCellsInCyclics++;
                }

            }
        }

    }

    if(preserveCyclics)
    {
        curProc++;
    }

    Info << "Number of cells in cyclics = " << nCellsInCyclics << ", total cells = " << mesh.V().size() << endl;
    Info << "Total cells to be decomposed = " << mesh.V().size() - nCellsInCyclics << endl;
    Info << "Average number of cells on remainder processors = " << (mesh.V().size() - nCellsInCyclics)/(nSubDomains-curProc) << endl;
    label nAvCells = (mesh.V().size() - nCellsInCyclics)/(nSubDomains-curProc);
    label nCellsUpdated = mesh.V().size() - nCellsInCyclics;
    label nAvCellsUpdated = nAvCells; 
    label nCoresUpdated = nSubDomains-curProc;

    forAll(cellZonesToDecompose, i)
    {
        label czi = mesh.cellZones().findZoneID(cellZonesToDecompose[i]);

        if(czi > -1)
        {
            const cellZone& cz = mesh.cellZones()[i];

            scalarField xZone(cz.size());
            scalarField yZone(cz.size());
//            SortableList<scalar> radiusZone(cz.size());
            scalarField radiusZone(cz.size());

            forAll(cz, j)
            {

                xZone[j] = mesh.C()[cz[j]].component(vector::X);
                yZone[j] = mesh.C()[cz[j]].component(vector::Y);

                radiusZone[j] = ::sqrt(sqr(xZone[j]) + sqr(yZone[j])) / maxRadius;
                normRadius[cz[j]] = radiusZone[j];
            }

//            radiusZone.sort();

//            Info << "radiusZone = " << radiusZone << endl;


            forAll(radiusZone, j)
            {

                isInZone[cz[j]] = true;

                nCellsInZones++;

                if(!cellsInPreservedPatches[cz[j]])
                {
                    cellsToProc[cz[j]] = radiusZone[j] / ( 1.0 / (scalar)processorsPerZones[i]) + curProc;
                }

            }

            curProc += processorsPerZones[i];
        }

    }

    Info << "number of cells in zones = " << nCellsInZones << endl;
    Info << "total number of cells in mesh = " << mesh.C().size() << endl;
    
    nCellsUpdated = nCellsUpdated - nCellsInZones;

    scalarField xRemainder(mesh.C().size() - nCellsInZones);
    scalarField yRemainder(mesh.C().size() - nCellsInZones);
    labelList remainderCellIndexes(mesh.C().size() - nCellsInZones);
    label curIndex = 0;

    Info << "1, curProc = " << curProc << endl;

    forAll(isInZone, i)
    {
        if(!isInZone[i])
        {
            xRemainder[curIndex] = mesh.C()[i].component(vector::X);
            yRemainder[curIndex] = mesh.C()[i].component(vector::Y);
            remainderCellIndexes[curIndex] = i;
            curIndex++;
        }
    }

    scalarField radiusRemainder(sqrt(sqr(xRemainder) + sqr(yRemainder))/maxRadius);

//  new

    SortableList<scalar> sortedRadius(sqrt(sqr(xRemainder) + sqr(yRemainder))/maxRadius);

    Info << "2" << endl;

    Info << "sortedRadius size = " << sortedRadius.size() << endl;

    scalar deltaR = 1e-4;
    scalar curRadius = 0;

    scalar maxRemainderRadius = max(radiusRemainder);
    label cellsInProc = 0;
    label curCell = 0;

    label deltaCell = mesh.V().size() - nCellsInCyclics - nAvCells * (nSubDomains - curProc);

    Info << "deltaCell = " << deltaCell << endl;
    label totInnerCells = 0;

    if(!forceGeometricalDecomposition)
    {

        for(label curCell = 0; curCell < radiusRemainder.size(); curCell++)
        {

            label curIndex = sortedRadius.indices()[curCell];
            label curCellIndex = remainderCellIndexes[curIndex];

            if
            (
                cellsInProc <= (nAvCellsUpdated)
            )
            {
                if(!cellsInPreservedPatches[curCellIndex])
                {
                    cellsToProc[curCellIndex] = curProc;
                    totInnerCells++;
                    cellsInProc++;
                }
            }
            else
            {
                if
                (
                    curCell > 0
                    &&
                    (
                        mag
                        (
                            sortedRadius[curCell] - sortedRadius[curCell-1]
                        )
                        >
                        distanceTol
                    )
                )
                {
                    nCoresUpdated -= 1;
                    nCellsUpdated -= cellsInProc;
                    nAvCellsUpdated = nCellsUpdated/nCoresUpdated;
                    curProc++;
                    Info << "reset cells in proc, curProc = " << curProc << ", cellsInProc = " << cellsInProc  << ", updated av cells = " << nAvCellsUpdated << endl;
                    cellsInProc = 0;
                    if(!cellsInPreservedPatches[curCellIndex])
                    {
                        cellsToProc[curCellIndex] = curProc;
                        totInnerCells++;
                        cellsInProc++;
        //                Info << "cellsInProc = " << cellsInProc << endl;
                    }
                }
                else
                {

                    if(!cellsInPreservedPatches[curCellIndex])
                    {
                        cellsToProc[curCellIndex] = curProc;
                        totInnerCells++;
                        cellsInProc++;
        //                Info << "cellsInProc = " << cellsInProc << endl;
                    }

                }
            }
        }

    }
    else
    {

        Info << "Forcing geometrical decomposition" << endl;

        curProc = 0;

        forAll(radiusRemainder, i)
        {
            if(!cellsInPreservedPatches[remainderCellIndexes[i]])
            {
                cellsToProc[remainderCellIndexes[i]] = radiusRemainder[i] / ( 1.0 / (scalar)processorsPerZones[cellZonesToDecompose.size()]) + curProc;
            }
        }


    }

    label layerFacesID = -1;

    if(mesh.faceZones().findZoneID(pistonLayerFacesName) > -1)
    {
        layerFacesID = mesh.faceZones().findZoneID(pistonLayerFacesName);
    }

    label nCellsInLayerFaces = 0;
    label nFixedCells = 0;
    
    if(layerFacesID > -1)
    {
    
        forAll(mesh.faceZones()[layerFacesID], fzi)
        {
            nCellsInLayerFaces += 2;
            label facei = mesh.faceZones()[layerFacesID][fzi];
            label ow = mesh.owner()[facei];
            label nei = mesh.neighbour()[facei];
            if(cellsToProc[ow] != cellsToProc[nei])
            {
                nFixedCells += 2;
                scalar minLabel = min(cellsToProc[ow],  cellsToProc[nei]);
                cellsToProc[ow] = minLabel;
                cellsToProc[nei] = minLabel;
            }

        }
    }
    else
    {
        WarningIn("Cannot find piston layer faces") << endl;
    }


    Info << "Number of fixed cells = " << nFixedCells << ", number of cells in pistonLayerFaces = " << nCellsInLayerFaces << endl;

    labelList cellsForEachProc(max(cellsToProc)+1, 0);
    forAll(cellsToProc, i)
    {
        cellsForEachProc[cellsToProc[i]]++;
    }



    forAll(cellsForEachProc, i)
    {
        Info    << "Number of cells in processor " << i << " = " << cellsForEachProc[i]
//                << ", avCells = " << nAvCells << ", diff = " << cellsForEachProc[i]/scalar(nAvCells) * 100 << "%" << endl;
                << ", avCells = " << nAvCells << ", diff = " << mag(cellsForEachProc[i]-scalar(nAvCells))/scalar(nAvCells) * 100 << "%" << endl;
    }

    if(max(cellsToProc)+1 != nSubDomains)
    {
        FatalErrorIn(args.executable()) << "Mesh decomposed into " << max(cellsToProc)+1 << " domains, but " << nSubDomains << " specified."
                    << " Try specifying a lower value for numberOfSubdomains or reducing the distanceTol parameter" << abort(FatalError);
    }
    else
    {
        Info << "Mesh correctly decomposed: numberOfSubdomains = " << nSubDomains << ", max(indexing+1) = " << max(cellsToProc)+1 << endl;
    }

    //Info << "max = " << max(cellsToProc) << endl;
    //Info << "min = " << min(cellsToProc) << endl;

    //Info << "pre processor indexing" << endl;

    volScalarField processorIndexing
    (
        IOobject
        (
            "processorIndexing",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimensionSet(0, 0, 0, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    Info<< "End\n" << endl;


    forAll(processorIndexing, i)
    {
        processorIndexing[i] = cellsToProc[i];
    }

    processorIndexing.write();
    normRadius.write();

    labelIOList processorIndexes
    (
        IOobject
        (
            "engineCylinderDecomposition",
            runTime.constant(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        cellsToProc
    );

    processorIndexes.write();

    Info << "curProc = " << curProc << endl;
