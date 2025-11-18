scalar ignitionMass = 0;

if(!setIgnitionLocations)
{
    Info << "Setting ignition locations" << endl;

    forAll(rho, celli)
    {
        if(normalizedC[celli] > ignitionThreshold)
        {
            label curSize = ignitionLocations.size();
            ignitionLocations.setSize(curSize+1);
            ignitionLocations[curSize] = mesh.C()[celli];
            ignitionVolume += mesh.V()[celli];

            ignitionMass += rho[celli]*normalizedC[celli]*mesh.V()[celli];
            ignitionCenter += rho[celli]*normalizedC[celli]*mesh.V()[celli]*mesh.C()[celli];

        }
    }

    label ignitionLocationsSize = ignitionLocations.size();

    reduce(ignitionLocationsSize, sumOp<label>());
    reduce(ignitionVolume, sumOp<scalar>());

    scalar ignitionDiameter = ::pow(6.0 * ignitionVolume / constant::mathematical::pi, 1.0/3.0);

    Info << "Found " << ignitionLocationsSize << " cells to ignite" << endl;
    Info << "Ignited volume = " << ignitionVolume*1e9 << " mm3;  diameter = " << ignitionDiameter*1e3 << " mm" << endl;

    ignitionTime = runTime.value();

    flameRadius0.value() = ignitionDiameter/2.0;
    flameRadius = flameRadius0;
}

if(!setIgnitionLocations)
{
    reduce(ignitionMass, sumOp<scalar>());
    reduce(ignitionCenter, sumOp<vector>());

    ignitionCenter /= ignitionMass;

    setIgnitionLocations = true;
}

Info << "ignition center : " << ignitionCenter << endl;

Info << "Ignition locations set" << endl;

Pout << "ignition locations size = " << ignitionLocations.size() << endl;

Info << "Initial flame radius set to : " << flameRadius0.value() << endl;

ignitionCells.setSize(0);

label curIgnitionCellIndex = 0;

if(ignitionLocations.size())
{
    forAll(ignitionLocations, loci)
    {

        //Pout << "search for ignition location = " << ignitionLocations[loci] << endl;

        label curCellIndex =  mesh.primitiveMesh::findCell(ignitionLocations[loci]);

        //Pout << "curCellIndex = " << curCellIndex << endl;

        if(curCellIndex == -1)
        {

              WarningIn("Cannot find cell at ignition location") << ignitionLocations[loci] << endl;
        }

        label curSize = ignitionCells.size();
        ignitionCells.setSize(curSize+1);

        ignitionCells[curSize] = curCellIndex;
        //Pout << "curCellIndex = " << ignitionCells[curIgnitionCellIndex] << endl;
        curIgnitionCellIndex++;

    }
}

/*
forAll(ignitionCells, celli)
{
    Pout << "Ignition cell : " << ignitionCells[celli] << ", position = " << ignitionLocations[celli] << endl;
}
*/