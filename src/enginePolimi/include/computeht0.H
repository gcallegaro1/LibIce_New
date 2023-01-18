        #ifdef _localheatTransfer
        
        scalarField ht0(nWallPatches);

        {
 
            #ifdef _nonReacting

            volScalarField& he = thermo.he();        
            surfaceScalarField heatFlux =
                fvc::interpolate(thermophysicalTransport->alphaEff())*fvc::snGrad(he);

            #else

            surfaceScalarField heatFlux =
                fvc::interpolate(thermophysicalTransport->alphaEff())*fvc::snGrad(hs);


            #endif

            const surfaceScalarField::Boundary& patchHeatFlux =
                heatFlux.boundaryField();

            label curPatch = 0;

            forAll(patchHeatFlux, patchi)
            {
                if (typeid(mesh.boundary()[patchi]) == typeid(wallFvPatch))
                {

                    ht0[curPatch] =
                    sum
                    (
                        mesh.magSf().boundaryField()[patchi]
                        *
                        patchHeatFlux[patchi]
                    );

                    curPatch++;

                }
            }

        }

        forAll(surfHeat, kk)
        {
            reduce(ht0[kk], sumOp<scalar>());
        }
        
        #endif

