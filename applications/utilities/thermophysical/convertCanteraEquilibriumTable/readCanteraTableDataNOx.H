       

    
    label tableSize = 1;
    if(zInterval.size())
    {
        tableSize *= zInterval.size();
    }
    if(noxInterval.size())
    {
        tableSize *= noxInterval.size();
    }
    if(tInterval.size())
    {
        tableSize *= tInterval.size();
    }
    if(pInterval.size())
    {
        tableSize *= pInterval.size();
    }
    if(z2Interval.size())
    {
        tableSize *= z2Interval.size();
    }
    if(ChiInterval.size())
    {
        tableSize *= ChiInterval.size();
    }
    if(c2Interval.size())
    {
        tableSize *= c2Interval.size();
    }

    Info << "table size for NOx is " << tableSize << endl;    
    
