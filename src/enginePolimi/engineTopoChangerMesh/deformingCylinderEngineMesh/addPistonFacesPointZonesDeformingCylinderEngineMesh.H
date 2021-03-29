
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

        if(!pistonCellsHeader.typeHeaderOk<cellZone>(true))
        {
            WarningIn
            (
                "deformingCylinderEngineMesh::addZonesAndModifiers()"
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

        if(!headCellsHeader.typeHeaderOk<cellZone>(true))
        {
            WarningIn
            (
                "deformingCylinderEngineMesh::addZonesAndModifiers()"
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

        }

    }
