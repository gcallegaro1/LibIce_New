scalarField zInterval(tableProperties.lookup("zValues"));


bool foundZValues = false;
bool foundEquivValues = false;

if(tableProperties.found("zValues"))
{
    foundZValues = true;
}
if(tableProperties.found("equivValues"))
{
    foundEquivValues = true;
}

if(foundEquivValues && foundZValues)
{
    FatalErrorIn("") << "Found both Z and Equiv value, please specify only one of them" << abort(FatalError);
}

scalarField interpolatedC(tableProperties.lookup("cValues"));

scalarField tInterval(0);
scalarField pInterval(0);
scalarField ChiInterval(0);

if(tableProperties.found("tValues"))
{
    tableProperties.lookup("tValues") >> tInterval;
}

if(tableProperties.found("ChiInterval"))
{
    tableProperties.lookup("ChiInterval") >> ChiInterval;
}

if(tableProperties.found("pValues"))
{
    tableProperties.lookup("pValues") >> pInterval;
}


forAll(interpolatedC, jj)
{
    forAll(interpolatedC, kk)
    {
        if(jj != kk)
        {
            if(interpolatedC[jj] == interpolatedC[kk])
            {
                FatalErrorIn("Duplicated progress variable value found, c1 = ") << interpolatedC[jj] << ", c2 = " << interpolatedC[kk] << abort(FatalError);
            }
        }
    }
}

forAll(zInterval, jj)
{
    forAll(zInterval, kk)
    {
        if(jj != kk)
        {
            if(zInterval[jj] == zInterval[kk])
            {
                FatalErrorIn("Duplicated mixture fraction value found, z1 = ") << zInterval[jj] << ", z2 = " << zInterval[kk] << abort(FatalError);
            }
        }
    }
}

forAll(tInterval, jj)
{
    forAll(tInterval, kk)
    {
        if(jj != kk)
        {
            if(tInterval[jj] == tInterval[kk])
            {
                FatalErrorIn("Duplicated temperature value found, t1 = ") << tInterval[jj] << ", t2 = " << tInterval[kk] << abort(FatalError);
            }
        }
    }
}

forAll(pInterval, jj)
{
    forAll(pInterval, kk)
    {
        if(jj != kk)
        {
            if(pInterval[jj] == pInterval[kk])
            {
                FatalErrorIn("Duplicated pInterval value found, p1 = ") << pInterval[jj] << ", p2 = " << pInterval[kk] << abort(FatalError);
            }
        }
    }
}


