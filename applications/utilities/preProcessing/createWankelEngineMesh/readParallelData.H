label nCores = 1;

IOdictionary decomposeParDict
(
    IOobject
    (
        "decomposeParDict",
        runTime.system(),
        runTime,
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE,
        false
    )
);

if(parRun)
{
    nCores = readLabel(decomposeParDict.lookup("numberOfSubdomains"));
}
