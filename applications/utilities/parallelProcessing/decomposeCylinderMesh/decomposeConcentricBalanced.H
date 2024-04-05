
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

    /*****************/

    dictionary decomposeConcentricDict(decompositionDict.subDict("concentricDivision"));
    scalar deltaR(readScalar(decomposeConcentricDict.lookup("deltaR")));

    vector meshAxis(0, 0, 0);

    if(decomposeConcentricDict.found("meshAxis"))
    {
        meshAxis = decomposeConcentricDict.lookup("meshAxis");
    }

    labelList decomposedCell(mesh.V().size(), false);

    forAll(decomposedCell, celli)
    {
        if(cellsInPreservedPatches[celli])
        {
            decomposedCell[celli] = true;
        }
    }

    scalar curR = deltaR;

    for(label i = curProc; i < nSubDomains-1; i++)
    {

        label nCellsInCurProc = 0;

        do
        {
            forAll(mesh.C(), celli)
            {
                if(!decomposedCell[celli])
                {
                    scalar distance =
                                        ::sqrt
                                        (
                                            ::sqr
                                            (
                                                mesh.C()[celli].x() - meshAxis.x()
                                            )
                                            +
                                            ::sqr
                                            (
                                                mesh.C()[celli].y() - meshAxis.y()
                                            )
                                        );


                    if(distance < curR)
                    {
                        /*
                        Info<< "distance = " << distance
                            << ", curR = " << curR
                            << ", curProc = " << curProc
                            << ", nCellsInCurProc = " << nCellsInCurProc
                            << ", nAvCells = " << nAvCells
                            << endl;
                        */
                        cellsToProc[celli] = curProc;
                        decomposedCell[celli] = true;
                        nCellsInCurProc++;
                    }
                }
            }

            curR += deltaR;

        }while(nCellsInCurProc < nAvCellsUpdated);
        
        nCoresUpdated -= 1;
        nCellsUpdated -= nCellsInCurProc;
        nAvCellsUpdated = nCellsUpdated/nCoresUpdated;

        Info<< "curProc = " << curProc
        << ", nCellsInCurProc = " << nCellsInCurProc
        << ", updated av cells = " << nAvCellsUpdated
        << ", nAvCells = " << nAvCells
        << endl;

        curProc++;

    }

    forAll(cellsToProc, celli)
    {
        if(!decomposedCell[celli])
        {
            cellsToProc[celli] = nSubDomains-1;
        }
    }

    /*****************/


    label layerFacesID = -1;

    if(mesh.faceZones().findZoneID(pistonLayerFacesName) > -1)
    {
        layerFacesID = mesh.faceZones().findZoneID(pistonLayerFacesName);
    }

    label nCellsInLayerFaces = 0;
    label nFixedCells = 0;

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
