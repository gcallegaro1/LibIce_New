IOdictionary chemistryProperties
(
    IOobject
    (
        "chemistryProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    )
);


wordList outputSpeciesToGet(chemistryProperties.lookup("outputSpeciesToGet"));

labelList outputSpeciesIndexes(outputSpeciesToGet.size(), -1);

forAll(outputSpeciesToGet, oi)
{
    forAll(Y, ns)
    {
        if(Y[ns].name() == outputSpeciesToGet[oi])
        {
            outputSpeciesIndexes[oi] = ns;    
        }
    }
}

forAll(outputSpeciesToGet, oi)
{
    if(outputSpeciesIndexes[oi] < 0)
    {
        FatalErrorIn("requested output species called ") << outputSpeciesToGet[oi] << " not found in the mechanism" << abort(FatalError);
    }
}

scalarField liftOffOHCoeffs(chemistryProperties.subDict("liftOff").lookup("liftOffOHCoeffs"));
scalarField liftOffTValues(chemistryProperties.subDict("liftOff").lookup("liftOffTValues"));

scalar xWinMin = -GREAT;
scalar xWinMax = GREAT;

scalar yWinMin = -GREAT;
scalar yWinMax = GREAT;

scalar zWinMin = -GREAT;
scalar zWinMax = GREAT;

Switch useOpticalWindow(false);

if(chemistryProperties.found("useOpticalWindow"))
{
    useOpticalWindow = Switch(chemistryProperties.lookup("useOpticalWindow"));
    if(useOpticalWindow)
    {
        dictionary opticalWindowDict(chemistryProperties.subDict("opticalWindow"));
        xWinMin = readScalar(opticalWindowDict.lookup("xWinMin"));
        xWinMax = readScalar(opticalWindowDict.lookup("xWinMax"));
        yWinMin = readScalar(opticalWindowDict.lookup("yWinMin"));
        yWinMax = readScalar(opticalWindowDict.lookup("yWinMax"));
        zWinMin = readScalar(opticalWindowDict.lookup("zWinMin"));
        zWinMax = readScalar(opticalWindowDict.lookup("zWinMax"));
    }
}
