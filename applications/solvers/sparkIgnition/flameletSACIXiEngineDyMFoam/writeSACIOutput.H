{
    scalar maxCValue = max(normalizedCFresh).value();

    scalar ZAtMaxC = 0;
    scalar ZAtMaxYI = 0;
    forAll(normalizedC, celli)
    {
        if(normalizedC[celli] == maxCValue)
        {
            ZAtMaxC = Z[celli];
        }
    }
    reduce(ZAtMaxC, maxOp<scalar>());

    scalar maxNotNormCValue = max(cFresh).value();
    
    if(procToWrite)
    {
        maxCFreshOut << runTime.timeName() << token::TAB << maxCValue << token::TAB << maxNotNormCValue << token::TAB << ZAtMaxC << endl;
    }
}

{
    scalar maxNotNormCValue = max(cTot).value();
    
    if(procToWrite)
    {
        maxCTotOut << runTime.timeName() << token::TAB << maxNotNormCValue << endl;
    }
}

freshBurntMassOut <<  runTime.timeName() << token::TAB << fvc::domainIntegrate(rho*normalizedCFresh).value() << endl;
