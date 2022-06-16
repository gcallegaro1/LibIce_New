PtrList<PtrList<PtrList<scalarField > > > outputData(7+nVirtualSpecies+nOutputSpecies);

Info << "output data size = " << outputData.size() << endl;

forAll(outputData, odi)
{

    outputData.set
    (
        odi,
        new PtrList<PtrList<scalarField> >(zInterval.size())
    );

  //  Info << "outputData " << odi <<  endl;

    forAll(outputData[odi], zi)
    {

        outputData[odi].set
        (
            zi,
            new PtrList<scalarField>(z2Interval.size())
        );

     //   Info << "outputData, z = " << zInterval[zi] << ", size = " << outputData[odi][zi].size() << endl;

        forAll(outputData[odi][zi], z2i)
        {
            outputData[odi][zi].set
            (
                z2i,
                new scalarField(0)
            );

          //  Info << "outputData, z2 = " << z2Interval[z2i] << ", size = " << outputData[odi][zi][z2i].size() << endl;

        }
    }

}

label curTimeIndex = 0;

labelList closestZCells(zInterval.size(), -1);

forAll(closestZCells, zi)
{
    label closestCelli = flamelets[0]->regionMesh().findCell(vector(zInterval[zi], 0 , 0));
    closestZCells[zi] = closestCelli;
}
