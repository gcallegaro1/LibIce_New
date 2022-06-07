label nWalls = 0; 
scalarField surfHeat(nWalls); 
{
	Info << "writing heat fluxes" << endl;
    surfaceScalarField heatFlux =
        fvc::interpolate(turbulence->alphaEff())*fvc::snGrad(hs);

    const surfaceScalarField::GeometricBoundaryField& patchHeatFlux =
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
            )
		    /
	        (runTime.rpm().value()*6.0);
            curPatch++;
        }
    }
    
    forAll(wallHeatFlux.boundaryField(), patchi)
    {
        wallHeatFlux.boundaryField()[patchi] = patchHeatFlux[patchi];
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
        heat << runTime.timeName() << " ";

        forAll(surfHeat, kk)
        {
            heat << surfHeat[kk] * nSectors  << "\t" ;
        }

        heat << endl;

        totHeatOut << runTime.timeName() << "\t" << sum(surfHeat) * nSectors  << endl;
}

