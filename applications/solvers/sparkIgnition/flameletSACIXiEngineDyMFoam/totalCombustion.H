forAll(normalizedC, celli)
{
    cTot[celli] = normalizedC[celli] + normalizedCFresh[celli];
    if (cTot[celli] > 1)
	{	
		cTot = 1;
	}
}
