PtrList<PtrList<PtrList<scalarField > > > outputNOxData(NOxOrder::END_);

Info << "outputNOxData size = " << outputNOxData.size() << endl;

forAll(outputNOxData, odi)
{

    outputNOxData.set
    (
        odi,
        new PtrList<PtrList<scalarField> >(zInterval.size())
    );

    forAll(outputNOxData[odi], zi)
    {

        outputNOxData[odi].set
        (
            zi,
            new PtrList<scalarField>(z2Interval.size())
        );

        forAll(outputNOxData[odi][zi], z2i)
        {
            outputNOxData[odi][zi].set
            (
                z2i,
                new scalarField(0)
            );

        }
    }

}
