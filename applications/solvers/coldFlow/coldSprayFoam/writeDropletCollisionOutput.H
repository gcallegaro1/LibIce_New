scalarList nDropletsMassColliOut(ncollisionIndex, 0.0);

forAllConstIter(basicSprayCloud, parcels, pIter)
{
    if( pIter().collisionIndex() > 0.5 &&  pIter().collisionIndex() < 1.5)
    {
        nDropletsMassColliOut[1] += pIter().nParticle() * pIter().mass(); //collesence
    }
    else if( pIter().collisionIndex() > 1.5 &&  pIter().collisionIndex() < 2.5)
    {
        nDropletsMassColliOut[2] += pIter().nParticle() * pIter().mass(); //streching seperation
    }
    else if( pIter().collisionIndex() > 2.5 &&  pIter().collisionIndex() < 3.5) 
    {
        nDropletsMassColliOut[3] += pIter().nParticle() * pIter().mass(); //reflexive separation
    }
    else if( pIter().collisionIndex() > 3.5 &&  pIter().collisionIndex() < 4.5)
    {
        nDropletsMassColliOut[4] += pIter().nParticle() * pIter().mass(); //bouncing
    }
    else if( pIter().collisionIndex() > 4.5 &&  pIter().collisionIndex() < 5.5)
    {
        nDropletsMassColliOut[5] += pIter().nParticle() * pIter().mass(); //shattering one satelite
    }
    else if( pIter().collisionIndex() > 5.5 &&  pIter().collisionIndex() < 6.5)
    {
        nDropletsMassColliOut[6] += pIter().nParticle() * pIter().mass(); //shattering uniform satelite
    }
    else
    {
        nDropletsMassColliOut[0] += pIter().nParticle() * pIter().mass(); // no collision
    }
}

reduce(nDropletsMassColliOut, sumOp<scalarList>());

dropColliOut << runTime.value() << "\t" ;

forAll(nDropletsMassColliOut, colli)
{
    dropColliOut << nDropletsMassColliOut[colli] << "\t" ;
}   

dropColliOut << endl;
