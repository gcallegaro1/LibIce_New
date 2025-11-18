    if(preserveCyclics)
    {
        Info << "YES preserve cyclics" << endl;
    }
    else
    {
        Info << "NOT preserve cyclics" << endl;
    }

    dictionary rayDivisionSubDict(decompositionDict.subDict("rayDivision"));

    scalar deltaR(readScalar(rayDivisionSubDict.lookup("deltaR")));
    scalar deltaTheta(readScalar(rayDivisionSubDict.lookup("deltaTheta")));

    deltaTheta *= constant::mathematical::pi/180.0;
    
    Info << "deltaTheta = " << deltaTheta << endl;

    label nAvCells = (mesh.V().size())/(nSubDomains);

    scalar r0(readScalar(rayDivisionSubDict.lookup("r0")));

    vector meshAxis(0, 0, 0);

    if(rayDivisionSubDict.found("meshAxis"))
    {
        meshAxis = rayDivisionSubDict.lookup("meshAxis");
    }

    wordList portsZones(0);
    if(rayDivisionSubDict.found("portsZones"))
    {
        portsZones = wordList(rayDivisionSubDict.lookup("portsZones"));
    }

    if(portsZones.size() > 2)
    {
        FatalErrorIn(args.executable()) << "A maximum number of two zones has to be specified" << abort(FatalError);
    }

    bool portsInMesh = false;
    label nCoresInPortsZones = 0;
    if(portsZones.size() > 0)
    {
        nCoresInPortsZones = readLabel(rayDivisionSubDict.lookup("nCoresInPortsZones"));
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

    Info << "Number of cyclic patches: " << nCyclics << endl;

    label remainderCells = nSubDomains;
    if(preserveCyclics)
    {
        remainderCells -= 1;
    }

    boolList cellsInPreservedPatches(mesh.C().size(), false);

    labelList cellsToProc(mesh.C().size(), -1);
    label nProc = 0;
    label curProc = 0;

    label nCellsInZones = 0;

    label nCellsInCyclics = 0;

    boolList decomposedCell(mesh.C().size(), false);
    labelList cellsInCores(nSubDomains, 0);

    bool foundCyclics = false;
    scalar angleOfSector = 2.0*constant::mathematical::pi;

    if(preserveCyclics)
    {
        Info << "preserveCyclics" << endl;
        forAll(mesh.boundary(), patchi)
        {
            if(isA<cyclicFvPatch>(mesh.boundary()[patchi]) && !foundCyclics)
            {
                if(mesh.boundary()[patchi].size() > 0)
                {
                    foundCyclics = true;
                    vector n = mesh.boundary()[patchi].Sf()[0];
                    n /= mag(n);
                    angleOfSector = 2.0 * ::acos(mag(n.y()));
                }
            }
        }
    }

    if(!foundCyclics)
    {
        preserveCyclics = false;
    }
    if(foundCyclics)
    {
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
                        decomposedCell[curCell] = true;
                        cellsInCores[curProc]++;
                        nCellsInCyclics++;
                    }

                }
            }

        }
    }



    if(preserveCyclics && foundCyclics)
    {
        curProc++;
    }

    Info << "curProc = " << curProc << endl;

    Info << "Computed angle of sector is " << angleOfSector*180. / constant::mathematical::pi << endl;

    label nCoresInCylinder = nSubDomains - nCoresInPortsZones;

    if(preserveCyclics)
    {
        nCoresInCylinder -= 1;
    }

    Info << "nCoresInCylinder = " << nCoresInCylinder << endl;
    Info << "nCoresInPortsZones = " << nCoresInPortsZones << endl;

    label nCylinderCellsUpdated = nCylinderCells;
    label nCylinderAvCells = (nCylinderCells-nCellsInCyclics)/nCoresInCylinder;
    label nCylinderAvCellsUpdated = nCylinderAvCells; 
    label nCoresInCylinderUpdated = nCoresInCylinder;

    if(preserveCyclics) 
    {
        nCoresInCylinder -= 1;
    }

    Info << "meshAxis = " << meshAxis << endl;

    Info << "Cylinder zone will be decomposed into " << nCoresInCylinder << " domains" << endl;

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

    }while(cellsInCores[curProc] < nCylinderAvCells);

    Info << "central core, found " << cellsInCores[curProc]  << ", av cells = " << nCylinderAvCells << endl;
    
    nCoresInCylinderUpdated -= 1;
    nCylinderCellsUpdated = nCylinderCells-nCellsInCyclics-cellsInCores[curProc];
    nCylinderAvCellsUpdated = nCylinderCellsUpdated/nCoresInCylinderUpdated;

    curProc++;
    
    Info << "curProc = " << curProc << endl;

    scalar sectorForProc = angleOfSector/(nCoresInCylinder-1);
    scalarField sectorStart(nCoresInCylinder, 0);
    labelList processorInSector(nCoresInCylinder-1, -1);
    scalar startAngle = 0;

    if(foundCyclics)
    {
        startAngle = -angleOfSector/2.0;
    }

    
    forAll(sectorStart, si)
    {
        sectorStart[si] = startAngle + scalar(si)*sectorForProc;
    }

    forAll(processorInSector, si)
    {
        processorInSector[si] = curProc+si;
    }

    scalar curAngle = startAngle;
    
    for(label i = 0; i < 2.0*constant::mathematical::pi/deltaTheta; i++)
    {
        scalar localSectorStart = curAngle;
        scalar localSectorEnd = curAngle + deltaTheta;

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
                    cellsToProc[celli] = curProc;
                    decomposedCell[celli] = true;
                    cellsInCores[curProc]++;
                }
            }
        }

        if(cellsInCores[curProc] > nCylinderAvCellsUpdated)
        {
            Info << "Cells in processor " << curProc << ": " << cellsInCores[curProc] << endl;
            nCoresInCylinderUpdated -= 1;
            nCylinderCellsUpdated -= cellsInCores[curProc];
            nCylinderAvCellsUpdated = nCylinderCellsUpdated/nCoresInCylinderUpdated;
            Info << "Updated av cells = " << nCylinderAvCellsUpdated << ", av cells = " << nCylinderAvCells << endl;
            curProc++;
        }

        curAngle += deltaTheta;
    }

    Info << "max cellsToProc = " << max(cellsToProc) << ", min cellsToProc = " << min(cellsToProc) << endl;
    
    label localProc = 0;

    curProc = max(processorInSector);

    if(!portsInMesh)
    {
        Info << "ports not found in mesh" << endl;
    }

    if(portsInMesh)
    {
        curProc++;
        label remainderCores = nCoresInPortsZones;
        label exhaustCores = nCoresInPortsZones/2;
        label intakeCores = nCoresInPortsZones - exhaustCores;

        Info << "Ports are in the mesh, they will be divided into: "
        << exhaustCores << " exhaustCores and "
        << intakeCores <<   " intakeCores." << endl;

        forAll(portsZones, pzi)
        {

            label curCores = exhaustCores;

            if(pzi == 1)
            {
                curCores = intakeCores;
            }

            label zoneID = mesh.cellZones().findZoneID(portsZones[pzi]);

            const labelList& zoneAddressing =
                            mesh.cellZones()[zoneID];

            dictionary portsDict(rayDivisionSubDict.subDict(portsZones[pzi]+"Coeffs"));

            label nx = readLabel(portsDict.lookup("nx"));
            label ny = readLabel(portsDict.lookup("ny"));
            label nz = readLabel(portsDict.lookup("nz"));

            if(nx*ny*nz != curCores)
            {
                Info << "The decomposition assigned for zone " << portsZones[pzi]
                    << " is " << nx*ny*nz
                    << " does not match the number of available cores for it: " << curCores << abort(FatalError);
            }

            vectorField cellCentersInZone(zoneAddressing.size());

            forAll(cellCentersInZone, ci)
            {
                label curCell = zoneAddressing[ci];
                cellCentersInZone[ci] = mesh.C()[curCell];
            }

            scalarField xZone(cellCentersInZone.size());

            forAll(xZone, xi)
            {
                xZone[xi] = cellCentersInZone[xi].x();
            }

            SortableList<scalar> xZoneSort(xZone);

            List<labelList> cellsInX(nx);

            label xSize = 0;
            for(label ix = 0; ix < nx - 1; ix++)
            {
                cellsInX[ix].setSize(cellCentersInZone.size()/nx, -1);
                xSize += cellCentersInZone.size()/nx;
            }
            cellsInX[cellsInX.size() - 1].setSize(zoneAddressing.size() - xSize);


            label xSortIndex = 0;
            forAll(cellsInX, ix)
            {
                forAll(cellsInX[ix], iix)
                {
                    cellsInX[ix][iix] = zoneAddressing[xZoneSort.indices()[xSortIndex]];
                    xSortIndex++;
                }
            }


            List<labelList> cellsInY(nx*ny);
            label curIndex = 0;

            for(label ix = 0; ix < nx; ix++)
            {

                label cellsInXSize = cellsInX[ix].size();
                label ySize = 0;

                scalarField yCoords(cellsInX[ix].size());
                forAll(yCoords, yi)
                {
                    yCoords[yi] = mesh.C()[cellsInX[ix][yi]].y();
                }

                SortableList<scalar> sortYCoords(yCoords);

                label curXIndex = 0;

                for(label iy = 0; iy < ny; iy++)
                {

                    if(iy < (ny-1))
                    {
                        cellsInY[curIndex].setSize(cellsInXSize/ny);

                        ySize += cellsInXSize/ny;

                        forAll(cellsInY[curIndex], ci)
                        {
                            cellsInY[curIndex][ci] = cellsInX[ix][sortYCoords.indices()[curXIndex]];
                            curXIndex++;
                        }

                    }
                    else
                    {
                        label lastSize = cellsInXSize-ySize;
                        cellsInY[curIndex].setSize(lastSize);

                        forAll(cellsInY[curIndex], ci)
                        {
                            cellsInY[curIndex][ci] = cellsInX[ix][sortYCoords.indices()[curXIndex]];
                            curXIndex++;
                        }

                    }

                    curIndex++;

                }

            }

            List<labelList> cellsInZ(nx*ny*nz);

            curIndex = 0;
            label curYIndex = 0;

            for(label ix = 0; ix < nx; ix++)
            {

                for(label iy = 0; iy < ny; iy++)
                {

                    label cellsInYSize = cellsInY[curYIndex].size();
                    label zSize = 0;

                    scalarField zCoords(cellsInY[curYIndex].size());
                    forAll(zCoords, zi)
                    {
                        zCoords[zi] = mesh.C()[cellsInY[curYIndex][zi]].z();
                    }

                    SortableList<scalar> sortZCoords(zCoords);

                    label yArrayIndex = 0;

                    for(label iz = 0; iz < nz; iz++)
                    {

                        if(iz < (nz-1))
                        {

                            cellsInZ[curIndex].setSize(cellsInYSize/nz);
                            zSize += cellsInYSize/nz;

                            forAll(cellsInZ[curIndex], ci)
                            {
                                cellsInZ[curIndex][ci] = cellsInY[curYIndex][sortZCoords.indices()[yArrayIndex]];
                                yArrayIndex++;

                                label curCell = cellsInZ[curIndex][ci];
                                cellsToProc[curCell] = curProc;
                                cellsInCores[curProc]++;

                            }

                            curProc++;

                        }
                        else
                        {

                            label lastSize = cellsInYSize-zSize;

                            cellsInZ[curIndex].setSize(lastSize);

                            forAll(cellsInZ[curIndex], ci)
                            {
                                cellsInZ[curIndex][ci] = cellsInY[curYIndex][sortZCoords.indices()[yArrayIndex]];
                                yArrayIndex++;

                                label curCell = cellsInZ[curIndex][ci];
                                cellsToProc[curCell] = curProc;
                                cellsInCores[curProc]++;

                            }


                            curProc++;

                        }

                        curIndex++;

                    }

                    curYIndex++;

                }

            }

        }

    }

    Info << "fixing the processor boundaries across the piston layer faces" << endl;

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

        if(nei == -1)
        {
            Info << "Face " << facei << " has negative neighbour " << nei << endl;
        }

        if(cellsToProc[ow] != cellsToProc[nei])
        {

            Info << "Face " << facei << ", cellsToProc[ow] = " << cellsToProc[ow] << ", cellsToProc[nei] = " << cellsToProc[nei] << ", center = " << mesh.faceCentres()[facei] << ", own = " << ow << ", nei = " << nei <<  endl;

            
            nFixedCells += 2;
            scalar minLabel = min(cellsToProc[ow],  cellsToProc[nei]);
            cellsToProc[ow] = minLabel;
            cellsToProc[nei] = minLabel;

            Info << "Face " << facei << ", cellsToProc[ow] = " << cellsToProc[ow] << ", cellsToProc[nei] = " << cellsToProc[nei] << endl;

        }
                
    }
    
    forAll(mesh.faceZones()[layerFacesID], fzi)
    {
        label facei = mesh.faceZones()[layerFacesID][fzi];
        label ow = mesh.owner()[facei];
        label nei = mesh.neighbour()[facei];
        if(cellsToProc[ow] != cellsToProc[nei])
        {
            Info << "Fix2 :Face " << facei << ", cellsToProc[ow] = " << cellsToProc[ow] << ", cellsToProc[nei] = " << cellsToProc[nei] << ", center = " << mesh.faceCentres()[facei] << ", own = " << ow << ", nei = " << nei <<  endl;

            cellsToProc[ow] = cellsToProc[nei];
        }                

    }    

    /*
    forAll(mesh.faceZones()[layerFacesID], fzi)
    {
        label facei = mesh.faceZones()[layerFacesID][fzi];
        label ow = mesh.owner()[facei];
        label nei = mesh.neighbour()[facei];
        if(cellsToProc[ow] != cellsToProc[nei])
        {
            Info << "2: Face " << facei << ", cellsToProc[ow] = " << cellsToProc[ow] << ", cellsToProc[nei] = " << cellsToProc[nei] << endl;
            cellsToProc[ow] = cellsToProc[nei];
        }                
    }    
    */
    
    forAll(mesh.C(), celli)
    {
        if(cellsToProc[celli] < 0)
        {
            Info << "mesh.C = " << mesh.C()[celli] << ", r = " << ::sqrt(sqr(mesh.C()[celli].x()) + sqr(mesh.C()[celli].y())) << endl;
            
            labelList cn = mesh.cellCells()[celli];
            
            label maxC2p = -1;
            
            forAll(cn, ici)
            {
                if(cellsToProc[cn[ici]] > maxC2p)
                {
                    maxC2p = cellsToProc[cn[ici]];
                }

            }            
                
            cellsToProc[celli] = maxC2p; 
                         
        }     
                         
    }
    
    cellsInCores = 0;

    forAll(cellsToProc, celli)
    {
        cellsInCores[cellsToProc[celli]]++;
    }


    Info << "Number of fixed cells = " << nFixedCells 
            << ", number of cells in pistonLayerFaces = " << nCellsInLayerFaces 
            << ", pistonLayerFaces size = " << mesh.faceZones()[layerFacesID].size() << endl;


    Info << "pre processorIndexing, time = " << runTime.timeName() << endl;

    volScalarField processorIndexing
    (
        IOobject
        (
            "processorIndexing",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimensionSet(0, 0, 0, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    Info << "forAll(processorIndexing, i)" << endl;
    forAll(processorIndexing, i)
    {
        processorIndexing[i] = cellsToProc[i];
    }

    processorIndexing.write();

    Info << "processorIndexes" << endl;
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

    Info << "processorIndexes.write()" << endl;
    processorIndexes.write();

    forAll(cellsInCores, ci)
    {
        if(cellsInCores[ci] < 1)
        {
            FatalErrorIn(args.executable()) << "No cells assigned to processor " << ci << ", reduce the numberOfSubdomains" << abort(FatalError);
        }
//        Info << "Processor " << ci << ", n cells = " << cellsInCores[ci] << endl;

        Info    << "Number of cells in processor " << ci << " = " << cellsInCores[ci]
                << ", avCells = " << nAvCells << ", diff = " << mag(cellsInCores[ci]-scalar(nAvCells))/scalar(nAvCells) * 100 << "%" << endl;

    }

    Info << "Finished Rays decomposition" << endl;

/*
    forAll(cellsForEachProc, i)
    {
        Info    << "Number of cells in processor " << i << " = " << cellsForEachProc[i]
                << ", avCells = " << nAvCells << ", diff = " << cellsForEachProc[i]/scalar(nAvCells) * 100 << "%" << endl;
    }
*/

