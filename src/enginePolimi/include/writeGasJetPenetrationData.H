forAll(gasJetPen, fi)
{
    const volScalarField& Zgas = mesh.lookupObject<volScalarField>(gasJetFieldNames[fi]);

    vector posInjector = jetNozzleLocations[fi];
    vector dirInjection = jetDirs[fi];

    scalar maxVapPen = -GREAT;

    forAll(Zgas, celli)
    {
        vector posCells = (Zgas.mesh().cellCentres()[celli] - posInjector);

        if(mag(posCells/mag(posCells) & dirInjection/mag(dirInjection)) > 0.98)
        {
            if((mag(posCells) > maxVapPen) && (Zgas[celli] > jetThreshold[fi]))
            {
                maxVapPen = mag((posCells));
            }
        }
    }

    reduce(maxVapPen, maxOp<scalar>());
    maxVapPen = max(maxVapPen, 0);
    
    *gasJetPen[fi] << runTime.timeName() << "\t" << maxVapPen << endl;
            
}

