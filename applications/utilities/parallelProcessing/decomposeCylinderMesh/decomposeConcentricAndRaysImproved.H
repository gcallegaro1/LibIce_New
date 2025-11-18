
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
    labelList cellsInCores(nSubDomains, 0);

    boolList isInZone(mesh.C().size(), false);

    boolList cellsInPreservedPatches(mesh.C().size(), false);

    label nProc = 0;
    label curProc = 0;

    label nCellsInZones = 0;

    label nCellsInCyclics = 0;

    bool foundCyclics = false;
    scalar angleOfSector = 2.0*constant::mathematical::pi;
    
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
                foundCyclics = true;
                vector n = mesh.boundary()[patchI].Sf()[0];
                n /= mag(n);
                angleOfSector = 2.0 * ::acos(mag(n.y()));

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
    label nCylinderAvCells = (mesh.V().size() - nCellsInCyclics)/(nSubDomains-curProc);
    label nCylinderCellsUpdated = mesh.V().size() - nCellsInCyclics;
    label nCylinderAvCellsUpdated = nCylinderAvCells; 
    label nCoresInCylinderUpdated = nSubDomains-curProc;

    /*****************/

    dictionary decomposeConcentricAndRaysDict(decompositionDict.subDict("concentricAndRaysDivision"));
    scalar deltaR(readScalar(decomposeConcentricAndRaysDict.lookup("deltaR")));
    scalar deltaTheta(readScalar(decomposeConcentricAndRaysDict.lookup("deltaTheta")));

    wordList portsZones(0);
    if(decomposeConcentricAndRaysDict.found("portsZones"))
    {
        portsZones = wordList(decomposeConcentricAndRaysDict.lookup("portsZones"));
    }

    if(portsZones.size() > 2)
    {
        FatalErrorIn(args.executable()) << "A maximum number of two zones has to be specified" << abort(FatalError);
    }

    bool portsInMesh = false;
    label nCoresInPortsZones = 0;
    if(portsZones.size() > 0)
    {
        nCoresInPortsZones = readLabel(decomposeConcentricAndRaysDict.lookup("nCoresInPortsZones"));
        portsInMesh = true;
    }

    boolList inPort(mesh.C().size(), false);

    label nPortCells = 0;

    forAll(portsZones, pzi)
    {

        label zoneID = mesh.cellZones().findZoneID(portsZones[pzi]);

        if(zoneID < 0)
        {
            FatalErrorIn(args.executable()) << "Cell zone called " << portsZones[pzi] << " does not exist, check the mesh cell zones" << abort(FatalError);
        }
        else
        {

            const labelList& zoneAddressing =
                            mesh.cellZones()[zoneID];

            nPortCells += zoneAddressing.size();

            forAll(zoneAddressing, i)
            {
                label curCell = zoneAddressing[i];
                inPort[curCell] = true;

            }
        }
    }

    label nCylinderCells = mesh.V().size() - nPortCells;

    deltaTheta *= constant::mathematical::pi/180.0;
    
    Info << "deltaTheta = " << deltaTheta << endl;

    vector meshAxis(0, 0, 0);

    if(decomposeConcentricAndRaysDict.found("meshAxis"))
    {
        meshAxis = decomposeConcentricAndRaysDict.lookup("meshAxis");
    }

    labelList decomposedCell(mesh.V().size(), false);
    labelList cellsToSector(mesh.V().size(), false);

    forAll(decomposedCell, celli)
    {
        if(cellsInPreservedPatches[celli])
        {
            decomposedCell[celli] = true;
        }
    }

    //////////////////////////////////////////////////////////////////

    label nIter = 0;

    do
    {

        forAll(mesh.C(), celli)
        {

            scalar distance = mag
                                (
                                    vector
                                    (
                                        mesh.C()[celli].x()-meshAxis.x(),
                                        mesh.C()[celli].y()-meshAxis.y(),
                                        0.0
                                    )
                                );

            if
            (
                distance < (nIter+1)*deltaR
                &&
                !cellsInPreservedPatches[celli]
                &&
                !inPort[celli]
                &&
                !decomposedCell[celli]
            )
            {
                cellsToProc[celli] = curProc;
                decomposedCell[celli] = true;
                cellsInCores[curProc]++;
            }

        }

        nIter++;

    }while(cellsInCores[curProc] < 0.95*nCylinderAvCells);

    Info << "central core, found " << cellsInCores[curProc]  << ", av cells = " << nCylinderAvCells << endl;
    
    nCoresInCylinderUpdated -= 1;
    nCylinderCellsUpdated = nCylinderCells-nCellsInCyclics-cellsInCores[curProc];
    nCylinderAvCellsUpdated = nCylinderCellsUpdated/nCoresInCylinderUpdated;

    curProc++;
    
    Info << "curProc = " << curProc << endl;

    //////////////////////////////////////////////////////////////////

    scalar curR = deltaR;

    scalar startAngle = 0;

    if(foundCyclics)
    {
        startAngle = -angleOfSector/2.0;
    }

    scalar curAngle = startAngle;

    for(label i = 0; i < 2.0*constant::mathematical::pi/deltaTheta; i++)
    {
        scalar localSectorStart = curAngle;
        scalar localSectorEnd = curAngle + deltaTheta;
        curR = deltaR;

        forAll(mesh.C(), celli)
        {
            if(!decomposedCell[celli])
            {
                scalar relX = mesh.C()[celli].x() - meshAxis.x();
                scalar relY = mesh.C()[celli].y() - meshAxis.y();

                scalar curAngle = 0;
                scalar dist = ::sqrt(sqr(relX)+sqr(relY));
                dist = max(dist, SMALL);            

                // angle between 0 and pi
                scalar cosAngle = relX/dist;

                if(relY >= 0)
                {
                    curAngle = ::acos(cosAngle);
                }
                else
                {
                    if(!foundCyclics)
                    {
                        curAngle = 2.0 * constant::mathematical::pi - ::acos(cosAngle);
                    }
                    else
                    {
                        curAngle = - ::acos(cosAngle);
                    }
                }


                if
                (
                    curAngle >= localSectorStart
                    &&
                    curAngle < localSectorEnd
                )
                {
                    cellsToSector[celli] = true; 
                    if(dist < curR)
                    {
                        cellsToProc[celli] = curProc;
                        decomposedCell[celli] = true;
                        cellsInCores[curProc]++;
                    }
                }
            }
        }

        if(cellsInCores[curProc] > 0.99*nCylinderAvCellsUpdated && nCoresInCylinderUpdated > 1)
        {
            Info << "Cells in processor " << curProc << ": " << cellsInCores[curProc] << endl;
            nCoresInCylinderUpdated -= 1;
            nCylinderCellsUpdated -= cellsInCores[curProc];
            nCylinderAvCellsUpdated = nCylinderCellsUpdated/nCoresInCylinderUpdated;
            Info << "Updated av cells = " << nCylinderAvCellsUpdated << ", av cells = " << nCylinderAvCells << endl;
            curProc++;
        }

        while(curR <= maxRadius)
        {
            curR += deltaR;

            forAll(cellsToSector, celli)
            {        
                if(cellsToSector[celli] && !decomposedCell[celli])
                {
                    scalar relX = mesh.C()[celli].x() - meshAxis.x();
                    scalar relY = mesh.C()[celli].y() - meshAxis.y();

                    scalar dist = ::sqrt(sqr(relX)+sqr(relY));
                    dist = max(dist, SMALL);          

                    if(dist < curR)
                    {
                        cellsToProc[celli] = curProc;
                        decomposedCell[celli] = true;
                        cellsInCores[curProc]++;
                    }
                }

            }

            if(cellsInCores[curProc] > 0.99*nCylinderAvCellsUpdated && nCoresInCylinderUpdated > 1)
            {
                Info << "Cells in processor " << curProc << ": " << cellsInCores[curProc] << endl;
                nCoresInCylinderUpdated -= 1;
                nCylinderCellsUpdated -= cellsInCores[curProc];
                nCylinderAvCellsUpdated = nCylinderCellsUpdated/nCoresInCylinderUpdated;
                Info << "Updated av cells = " << nCylinderAvCellsUpdated << ", av cells = " << nCylinderAvCells << endl;
                curProc++;
            }
        }
               
        curAngle += deltaTheta;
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
                << ", avCells = " << nCylinderAvCells << ", diff = " << mag(cellsForEachProc[i]-scalar(nCylinderAvCells))/scalar(nCylinderAvCells) * 100 << "%" << endl;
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
