
    if(!useCellZoneForIgnition)
    {

        UInterpolator = (interpolation<vector>::New(interpolationSchemes, U));

        flameKernelCell = mesh.findCell(flameKernelPosition);

        flameKernelVelocity = vector::zero;
        ZAtFlameKernelCell = 0;
        
        bool foundFlameKernel = false;        
        
        if(flameKernelCell > -1)
        {
            foundFlameKernel = true;
            flameKernelVelocity = (UInterpolator().interpolate(flameKernelPosition, flameKernelCell));
            ZAtFlameKernelCell = Z[flameKernelCell];
            SuAtFlameKernelCell = SuLimit[flameKernelCell];
        }
        
        reduce(foundFlameKernel, orOp<bool>());
        
        if(!foundFlameKernel && movingKernel)
        {
            Info << "Flame kernel cell not found, flame kernel cannot be moved" << endl;
        }

        reduce(flameKernelVelocity, sumOp<vector>());
        reduce(ZAtFlameKernelCell, maxOp<scalar>());
        reduce(SuAtFlameKernelCell, maxOp<scalar>());

        flameKernelPosition += flameKernelVelocity*runTime.deltaTValue();

        vectorField newKernelLocations(ign.sites().size());
        newKernelLocations[0] = flameKernelPosition;
        if(movingKernel)
        {
            ign.setLocation(newKernelLocations);
        }
        
                
                

        forAll (ign.sites(), i)
        {
            const ignitionSite& ignSite = ign.sites()[i];

            if (ignSite.igniting())
            {
                
                Info << "Site " << i << " is igniting; igniting " << ignSite.cells().size() << " cells" << endl;                

                if(!afterIgnition)
                {
                    afterIgnition = true;
                }

                forAll(ignSite.cells(), icelli)
                {
                    scalar curDist = mag(ignSite.location() - mesh.C()[icelli]);

                    label ignCell = ignSite.cells()[icelli];

                    /*
                    Info<< "Igniting cell " << ignCell;

                    Info<< " state :"
                        << ' ' << b[ignCell]
                        << ' ' << Xi[ignCell]
                        << ' ' << Su[ignCell]
                        << ' ' << mgb[ignCell]
                        << endl;

                    Info<< "curDist = " << curDist << ", flameRadius = " << monoDimFlameKernels[i]().flameRadius() << endl;
                    */

                    bEqn.diag()[ignSite.cells()[icelli]] +=
                    (
                        ignSite.strength()*ignSite.cellVolumes()[icelli]
                       *rhou[ignSite.cells()[icelli]]/ignSite.duration()
                    )/(b[ignSite.cells()[icelli]] + 0.001);
                }
            }
        }

        UInterpolator.clear();

    }
    else
    {

        label ignitionCellsID = mesh.cellZones().findZoneID(ignitionCellZoneName);
        const cellZone& icz = mesh.cellZones()[ignitionCellsID];

        if (ignSite.igniting())
        {

            if(!afterIgnition)
            {
                afterIgnition = true;
            }


            forAll(icz, iczi)
            {
                label celli = icz[iczi];

                bEqn.diag()[celli] +=
                (
                    ignSite.strength()*mesh.V()[celli]
                   *rhou[celli]/ignSite.duration()
                )/(b[celli] + 0.001);

            }
        }
    }
