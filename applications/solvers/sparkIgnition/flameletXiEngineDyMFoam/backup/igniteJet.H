    if(igniteJet)
    {

        boolList isPrechamberCell(rho.size(), false);

        if(prechamberZoneIndex > -1)
        {
            const cellZone& prechamberZone = mesh.cellZones()[prechamberZoneIndex];
                forAll(prechamberZone, pzi)
        
            forAll(prechamberZone, pzi)
            {
                label celli = prechamberZone[pzi];
                isPrechamberCell[celli] = true;
            }        
        }

        volScalarField tTurb = turbulence->k()/turbulence->epsilon();        
        
        forAll(rho, celli)
        {
            if(!isPrechamberCell[celli])
            {
                if
                (
                    b[celli] < bMinJet
                    &&
                    jetT[celli] > jetThreshold
                )
                {

                    bEqn.diag()[celli] +=
                    (
                        cTurbJet*mesh.V()[celli]
                       *rhou[celli]/tTurb[celli]
                    )/(b[celli] + 0.001);
                    
                }
            }
        }

        
    }



