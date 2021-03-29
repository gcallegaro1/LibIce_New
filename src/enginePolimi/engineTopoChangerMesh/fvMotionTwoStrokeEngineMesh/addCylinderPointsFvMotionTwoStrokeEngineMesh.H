    {

        IOobject outputHeader
        (
            cylinderPointSetName_,
            time().constant()+"/polyMesh/sets/",
            *this,
            IOobject::MUST_READ
        );

        if(!outputHeader.typeHeaderOk<pointSet>(true))
        {
            WarningIn
            (
                "fvMotionEngineMesh::addZonesAndModifiers()"
            )   << "pointSet called " << cylinderPointSetName_
                << " does not exist. Continuing mesh motion without cylinder output cells" << endl;

            pz.append
            (
                new pointZone
                (
                    "cylinderPoints",
                    labelList(0),
                    nPointZones,
                    pointZones()
                )
            );

            nPointZones++;

        }
        else
        {

            pointSet cylinderPointSet(*this, cylinderPointSetName_);

            labelList cylinderPointSetList = cylinderPointSet.toc();

            pz.append
            (
                new pointZone
                (
                    "cylinderPoints",
                    cylinderPointSetList,
                    nPointZones,
                    pointZones()
                )
            );

            nPointZones++;

        }

    }
