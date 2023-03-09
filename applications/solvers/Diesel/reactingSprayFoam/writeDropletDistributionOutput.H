labelList nDropletsInDiamOut(nDropOutIntervals, 0);

forAllConstIter(basicSprayCloud, parcels, pIter)
{
    if( pIter().d() < diamOutValues[0])
    {
        nDropletsInDiamOut[0]++;
    }
    else if( pIter().d() > diamOutValues[nDropletsInDiamOut.size() - 1])
    {
        nDropletsInDiamOut[nDropletsInDiamOut.size() - 1]++;
    }
    else
    {
        for(label diami = 1; diami < nDropletsInDiamOut.size() - 1; diami++)
        {
            if(pIter().d() > diamOutValues[diami-1] && pIter().d() < diamOutValues[diami])
            {   
                nDropletsInDiamOut[diami]++;                
            }
        }
    }
}

reduce(nDropletsInDiamOut, sumOp<labelList>());

dropDistrOut << runTime.value() << "\t" ;

forAll(nDropletsInDiamOut, diami)
{
    dropDistrOut << nDropletsInDiamOut[diami] << "\t" ;

}   

dropDistrOut << endl;


