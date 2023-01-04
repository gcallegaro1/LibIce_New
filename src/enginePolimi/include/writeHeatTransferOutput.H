
label nWalls = 0;
scalarField surfHeat(nWalls);
{
        Info << "writing heat fluxes" << endl;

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

        forAll(patchHeatFlux, patchi)
        {
            if (typeid(mesh.boundary()[patchi]) == typeid(wallFvPatch))
            {
                nWalls++;
            }
        }

        surfHeat.setSize(nWalls, 0);

        label curPatch = 0;

        forAll(patchHeatFlux, patchi)
        {
            if (typeid(mesh.boundary()[patchi]) == typeid(wallFvPatch))
            {
                surfHeat[curPatch] =
                sum
                (
                    mesh.magSf().boundaryField()[patchi]
                    *
                    patchHeatFlux[patchi]
                );
                curPatch++;
            }
        }

        volScalarField::Boundary& wallHeatFluxBoundary = wallHeatFlux.boundaryFieldRef();

        forAll(wallHeatFluxBoundary, patchi)
        {
            wallHeatFluxBoundary[patchi] = patchHeatFlux[patchi];
        }

}

forAll(surfHeat, kk)
{
    reduce(surfHeat[kk], sumOp<scalar>());
}

if
(
    !Pstream::parRun()
    ||
    (Pstream::parRun() && Pstream::master())
)
{
        #ifdef _isEngineSolver

            heatOut << runTime.timeName() << " ";

            scalar convCoeff = 1.0;
                
            if(isA<crankConRod>(runTime))
            {
                convCoeff = (runTime.rpm().value()*6.0);
            }

            forAll(surfHeat, kk)
            {
                
            
                heatOut << surfHeat[kk] * nSectors / convCoeff  << "\t" ;

                #ifdef _splitHeatTransfer
                    *splitHeatOut[kk] << runTime.timeName() << "\t" << surfHeat[kk] * nSectors / convCoeff << endl;
                #endif
            }

            heatOut << endl;

            totHeatOut << runTime.timeName() << "\t" << sum(surfHeat) * nSectors  / convCoeff << endl;

        #else

            heatOut << runTime.timeName() << " ";

            forAll(surfHeat, kk)
            {
                heatOut << surfHeat[kk] * nSectors  << "\t" ;

                #ifdef _splitHeatTransfer
                    *splitHeatOut[kk] << runTime.timeName() << "\t" << surfHeat[kk] * nSectors << endl;
                #endif
            }

            heatOut << endl;

            totHeatOut << runTime.timeName() << "\t" << sum(surfHeat) * nSectors   << endl;

        #endif
}
