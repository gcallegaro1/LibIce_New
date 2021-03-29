{
    for (label valveI = 0; valveI < nValves(); valveI++)
    {

        // for each valve the following zones have to be created:
        //
        //  - movingFaceZone
        //  - movingPointZone
        //  - staticFaceZone
        //  - staticPointZone

        IOobject movingCellsHeader
        (
            valves_[valveI].movingCellsName(),
            time().constant()+"/polyMesh/sets/",
            *this,
            IOobject::MUST_READ
        );

        if(!movingCellsHeader.typeHeaderOk<cellSet>(true))
        {
            WarningIn
            (
                "fvMotionEngineMesh::addZonesAndModifiers()"
            )   << "cellSet called " << valves_[valveI].movingCellsName()
                << " does not exist. Continuing mesh motion without rigid motion points for valve " << valves_[valveI].name() << endl;

            cz.append
            (
                new cellZone
                (
                    "movingCellsV" + Foam::name(valveI + 1),
                    labelList(0),
                    nCellZones,
                    cellZones()
                )
            );

            nCellZones++;


        }
        else
        {
            cellSet movingCellsSet(*this, valves_[valveI].movingCellsName());

            labelList movingCells = movingCellsSet.toc();

            cz.append
            (
                new cellZone
                (
                    "movingCellsV" + Foam::name(valveI + 1),
                    movingCells,
                    nCellZones,
                    cellZones()
                )
            );

            nCellZones++;


        }

        IOobject staticCellsHeader
        (
            valves_[valveI].staticCellsName(),
            time().constant()+"/polyMesh/sets/",
            *this,
            IOobject::MUST_READ
        );


        if(!staticCellsHeader.typeHeaderOk<cellSet>(true))        
        {
            WarningIn
            (
                "fvMotionEngineMesh::addZonesAndModifiers()"
            )   << "cellSet called " << valves_[valveI].staticCellsName()
                << " does not exist. Continuing mesh motion without static points for valve " << valves_[valveI].name() << endl;

            cz.append
            (
                new cellZone
                (
                    "staticCellsV" + Foam::name(valveI + 1),
                    labelList(0),
                    nCellZones,
                    cellZones()
                )
            );

            nCellZones++;

        }
        else
        {
            cellSet staticCellSet(*this, valves_[valveI].staticCellsName());

            labelList staticCells = staticCellSet.toc();

            cz.append
            (
                new cellZone
                (
                    "staticCellsV" + Foam::name(valveI + 1),
                    staticCells,
                    nCellZones,
                    cellZones()
                )
            );

            nCellZones++;

        }
    }
}
