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
        }
        
        reduce(foundFlameKernel, orOp<bool>());
        
        if(!foundFlameKernel && movingKernel)
        {
            Info << "Flame kernel cell not found, flame kernel cannot be moved" << endl;
        }

        reduce(flameKernelVelocity, sumOp<vector>());
        reduce(ZAtFlameKernelCell, maxOp<scalar>());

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
        
                forAll(ignSite.cells(), icelli)
                {

                    label ignCell = ignSite.cells()[icelli];

                    cEqn.source()[ignSite.cells()[icelli]] +=
                    (
                        ignSite.strength()*ignSite.cellVolumes()[icelli]
                       *rhou[ignSite.cells()[icelli]]/ignSite.duration()
                    )*(cMax[ignSite.cells()[icelli]] - c0[ignSite.cells()[icelli]])
                    *(1.0-normalizedC[ignSite.cells()[icelli]] + 0.001);
                    
                    Info << "pv source ignition = " << cEqn.diag()[ignSite.cells()[icelli]] << endl;
                }
            }
        }

        UInterpolator.clear();

    }
    else
    {

        label ignitionCellsID = mesh.cellZones().findZoneID(ignitionCellZoneName);
        const cellZone& icz = mesh.cellZones()[ignitionCellsID];

        forAll (ign.sites(), i)
        {
            const ignitionSite& ignSite = ign.sites()[i];

            if (ignSite.igniting())
            {

                forAll(icz, iczi)
                {
                    label celli = icz[iczi];

                    cEqn.source()[celli] +=
                    (
                        ignSite.strength()*mesh.V()[celli]
                       *rhou[celli]/ignSite.duration()
                    )*(cMax[celli] - c0[celli])
                    *(1.0-normalizedC[celli] + 0.001);

                }
            }
        }            
    }

