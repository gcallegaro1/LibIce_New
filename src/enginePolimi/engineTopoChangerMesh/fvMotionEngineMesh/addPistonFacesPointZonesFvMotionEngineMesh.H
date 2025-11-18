
    // Add the piston points zone
    if (piston().patchID().active())
    {
        IOobject pistonCellsHeader
        (
            piston().pistonCellSetName(),
            time().constant()+"/polyMesh/sets/",
            *this,
            IOobject::MUST_READ
        );

        //if(!pistonCellsHeader.headerOk())
        if(!pistonCellsHeader.typeHeaderOk<cellSet>(true))
        {
            WarningIn
            (
                "fvMotionEngineMesh::addZonesAndModifiers()"
            )   << "cellSet called " << piston().pistonCellSetName()
                << " does not exist. Continuing mesh motion without piston points" << endl;

            cz.append
            (
                new cellZone
                (
                    "movingPistonCells",
                    labelList(0),
                    nCellZones,
                    cellZones()
                )
            );

            nCellZones++;

        }
        else
        {
            cellSet movingPistonCells(*this, piston().pistonCellSetName());

            labelList pistonCells = movingPistonCells.toc();


            cz.append
            (
                new cellZone
                (
                    "movingPistonCells",
                    pistonCells,
                    nCellZones,
                    cellZones()
                )
            );

            nCellZones++;

        }

    }

    {

        IOobject headCellsHeader
        (
            headCellSetName_,
            time().constant()+"/polyMesh/sets/",
            *this,
            IOobject::MUST_READ
        );

        //if(!headCellsHeader.headerOk())
        if(!headCellsHeader.typeHeaderOk<cellSet>(true))
        {
            WarningIn
            (
                "fvMotionEngineMesh::addZonesAndModifiers()"
            )   << "cellSet called " << headCellSetName_
                << " does not exist. Continuing mesh motion without head points" << endl;

            cz.append
            (
                new cellZone
                (
                    "headCells",
                    labelList(0),
                    nCellZones,
                    cellZones()
                )
            );

            nCellZones++;
        }
        else
        {
            cellSet fixedHeadCells(*this, headCellSetName_);

            labelList headCells = fixedHeadCells.toc();

            cz.append
            (
                new cellZone
                (
                    "headCells",
                    headCells,
                    nCellZones,
                    cellZones()
                )
            );

            nCellZones++;
            Info << "Fixed headCells named: " << headCellSetName_ << endl;

        }

    }

    {
        IOobject fixedPointsHeader
        (
            fixedPointsName_,
            time().constant()+"/polyMesh/sets/",
            *this,
            IOobject::MUST_READ
        );

        if(!fixedPointsHeader.typeHeaderOk<pointSet>(true))
        {
            WarningIn
            (
                "fvMotionEngineMesh::addZonesAndModifiers()"
            )   << "cellSet called " << fixedPointsName_
                << " does not exist. Continuing mesh motion without head points" << endl;

            pz.append
            (
                new pointZone
                (
                    "fixedPoints",
                    labelList(0),
                    nPointZones,
                    pointZones()
                )
            );

            nPointZones++;
        }
        else
        {
            pointSet fixedPoints(*this, fixedPointsName_);

            labelList pointLabels = fixedPoints.toc();

            pz.append
            (
                new pointZone
                (
                    "fixedPoints",
                    pointLabels,
                    nPointZones,
                    pointZones()
                )
            );

            nPointZones++;

        }
    }    
    
    //- Create pointZone for liner points and all patches that needed to be handled in the same way, if ports are present
    if(portsLiner_)
    {
        DynamicList<word> linerPatchList(0);


        //- The liner will be always handled
        linerPatchList.append(linerName_);


        //- Check if additional patches needed to be hanlded in the same way
        if(engTime().engineDict().found("addLinerNames"))
        {
            linerPatchList.append(addLinerNames_);
            
            label totalLinerPatchList = linerPatchList.size();
            
            if(totalLinerPatchList > 1)
            {
            
                Info << "--> For the following " << totalLinerPatchList-1 << " patches will be created pointZones." << endl;
            }
            else
            {
                Info << "--> 'addLinerNames' entry inside 'constant/engineGeometry' dictionary is empty!" << endl;
            }
        }

        forAll(linerPatchList, pointSetI)
        { 
            IOobject fixedPointsHeader
            (
                linerPatchList[pointSetI]+"PointSet",
                time().constant()+"/polyMesh/sets/",
                *this,
                IOobject::MUST_READ
            );

            if(!fixedPointsHeader.typeHeaderOk<pointSet>(true))
            {
                WarningIn
                (
                    "fvMotionEngineMesh::addZonesAndModifiers()"
                )   << "pointSet called " << linerPatchList[pointSetI] << "PointSet"
                    << " does not exist. Continuing mesh motion without " << linerPatchList[pointSetI] << " points" << endl;
            }
            else
            {
                pointSet fixedPointsSet(*this, linerPatchList[pointSetI]+"PointSet");

                labelList pointLabels = fixedPointsSet.toc();

                pz.append
                (
                    new pointZone
                    (
                        linerPatchList[pointSetI]+"Points",
                        pointLabels,
                        nPointZones,
                        pointZones()
                    )
                );

                nPointZones++;

            }
        }
    }
    
