volScalarField pp
(
    IOobject
    (
        "p",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    ),
    mesh
);


Pav << runTime.timeName() << "\t" << pp.weightedAverage(mesh.V()).value() << endl;
Tav << runTime.timeName() << "\t" << T.weightedAverage(mesh.V()).value() << endl;

Info << "max p = " << max(p) << ", min p = " << min(p) << endl;
Info << "max T = " << max(T) << ", min T = " << min(T) << endl;

scalar cylMass = fvc::domainIntegrate(rho).value();

{

    scalar cylMass = fvc::domainIntegrate(rho).value();

    label curFile = 0;

    forAll(speciesMass, kk)
    {
        speciesMass[curFile] << runTime.timeName() << "\t" << fvc::domainIntegrate(rho*Y[outputSpeciesIndexes[kk]]).value()/(cylMass+SMALL) << endl;
        speciesTotMass[curFile] << runTime.timeName() << "\t" << fvc::domainIntegrate(rho*Y[outputSpeciesIndexes[kk]]).value() << endl;
        curFile++;
    }

}

scalar maxOH = -GREAT;
scalar maxT = -GREAT;

if(OHindex > -1)
{
    maxOH = max(Y[OHindex]).value();
    maxOHValue << runTime.timeName() << "\t" << maxOH << endl;
}

maxT = max(T).value();

maxTValue << runTime.timeName() << "\t" << maxT << endl;

if(OHindex > -1)
{

    volScalarField& Yoh = Y[OHindex];

    scalarField OHPos(liftOffOHCoeffs.size(), GREAT);
    scalarField lolTPos(liftOffTValues.size(), GREAT);
    scalarField lolOHPos(liftOffOHCoeffs.size(), GREAT);
    scalarField TPos(liftOffTValues.size(), GREAT);

    boolList foundOHpos(liftOffOHCoeffs.size(), false);
    boolList foundlolTPos(liftOffTValues.size(), false);
    boolList foundlolOHPos(liftOffOHCoeffs.size(), false);
    boolList foundTPos(liftOffTValues.size(), false);

    scalar maxTPos = GREAT;
    scalar maxOHPos = GREAT;

    bool foundMaxTPos = false;
    bool foundMaxOHPos = false;


    forAll(injDist, celli)
    {

        if
        (
            Yoh[celli] > .99 * maxOH
            &&
            Yoh[celli] < 1.01 * maxOH
            &&
            maxOH > 1e-6
            &&
            injDist[celli] < maxOHPos
        )
        {
            foundMaxOHPos = true;
            maxOHPos = injDist[celli];
        }

        forAll(liftOffOHCoeffs, kk)
        {
            if
            (
                Yoh[celli] > liftOffOHCoeffs[kk] * maxOH
                &&
                maxOH > 1e-6
                &&
                injDist[celli] < lolOHPos[kk]
                &&
                T[celli] > 1500.0
            )
            {
                foundlolOHPos[kk] = true;
                lolOHPos[kk] = injDist[celli];
            }
        }


        forAll(liftOffTValues, kk)
        {
            if
            (
                T[celli] > (1.0 - 1e-2) * liftOffTValues[kk]
                &&
                T[celli] < (1.0 + 1e-2) * liftOffTValues[kk]
                &&
                injDist[celli] < lolTPos[kk]
            )
            {
                foundlolTPos[kk] = true;
                lolTPos[kk] = injDist[celli];
            }
        }

        if
        (
            T[celli] > (1.0 - 1e-2) * maxT
            &&
            T[celli] < (1.0 + 1e-2) * maxT
            &&
            injDist[celli] < maxTPos
            &&
            T[celli] > 1500.0
        )
        {
            maxTPos = injDist[celli];
            foundMaxTPos = true;
        }

    }

    reduce(foundMaxTPos, orOp<bool>());
    reduce(foundMaxOHPos, orOp<bool>());
   
    forAll(lolOHPos, kk)
    {
        reduce(lolOHPos[kk], minOp<scalar>());
        reduce(foundlolOHPos[kk], orOp<bool>());
        reduce(foundOHpos[kk], orOp<bool>());
    }

    forAll(lolTPos, kk)
    {
        reduce(lolTPos[kk], minOp<scalar>());
        reduce(foundlolTPos[kk], orOp<bool>());
        reduce(foundTPos[kk], orOp<bool>());
    }

    reduce(maxOHPos, minOp<scalar>());
    reduce(maxTPos, minOp<scalar>());


    forAll(foundlolOHPos, kk)
    {
        if(foundlolOHPos[kk])
        {
            LOLOHLengths[kk] << runTime.timeName() << "\t" << lolOHPos[kk] << endl;
        }

    }

    forAll(foundlolTPos, kk)
    {
        if(foundlolTPos[kk])
        {
            LOLTLengths[kk] << runTime.timeName() << "\t" << lolTPos[kk] << endl;
        }
    }

    if(foundMaxTPos)
    {
        maxTLoc << runTime.timeName() << "\t" << maxTPos << endl;
    }

    if(foundMaxOHPos)
    {
        maxOHLoc << runTime.timeName() << "\t" << maxTPos << endl;
    }

}


if(CH2Oindex > -1)
{

    scalar maxCH2O = max(Y[CH2Oindex]).value();

    maxCH2OValue << runTime.timeName() << "\t" << maxCH2O << endl;

    volScalarField& Ych2o = Y[CH2Oindex];

    scalar maxCH2OPos = GREAT;

    bool foundCH2Opos = false;

    forAll(injDist, celli)
    {
        if
        (
            Ych2o[celli] > .99 * maxCH2O
            &&
            Ych2o[celli] < 1.01 * maxCH2O
            &&
            maxCH2O > 1e-6
            &&
            injDist[celli] < maxCH2OPos
        )
        {
            foundCH2Opos = true;
            maxCH2OPos = injDist[celli];
        }

    }

    reduce(maxCH2OPos, minOp<scalar>());
    reduce(foundCH2Opos, orOp<bool>());

    if(foundCH2Opos)
    {
        CH2OLength << runTime.timeName() << "\t" << maxCH2OPos << endl;
    }

}


ReactivePen << runTime.timeName() << "\t" << parcels.vaporPenetration(Z, 0.001) << endl;


scalar airMassInZStoich = 0.0;
scalar airMassEntrained = 0.0;

/*
forAll(Z, celli)
{
    scalar afStoich = 1.0 /  flamelets->stoichiometricMixtureFraction() - 1.0;
    scalar afCell = 1.0 / (Z[celli]+SMALL) - 1.0;
        
    scalar eqvr = afStoich/(afCell + SMALL);

    if
    (
        eqvr > 0.5
        &&
        eqvr < 1.5 
    )
    {
        airMassInZStoich += rho[celli] * mesh.V()[celli] * (1.0 - Z[celli]);
    }
    

    if
    (
        eqvr > 0.1
        &&
        eqvr < 10 
    )
    {
        airMassEntrained += rho[celli] * mesh.V()[celli] * (1.0 - Z[celli]);
    }

}

reduce(airMassInZStoich, sumOp<scalar>());
reduce(airMassEntrained, sumOp<scalar>());

if(Pstream::parRun() && Pstream::master)
{
    airInStoichZ << runTime.value() << "\t" << airMassInZStoich << "\t" << airMassEntrained << endl;
}

if(!Pstream::parRun())
{
    airInStoichZ << runTime.value() << "\t" << airMassInZStoich << "\t" << airMassEntrained << endl;
}
*/
