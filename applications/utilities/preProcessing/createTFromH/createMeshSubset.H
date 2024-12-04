//- Create the labelList storing the mesh subset, realted to the specified cellSet

const bool calcOnCellSet = args.optionFound("cellSet");
word cellSetName;

if(calcOnCellSet)
{
    cellSetName = args["cellSet"];
    Info<< "Field T will be created only inside the cellSet called '" << cellSetName << "'" << endl;
    
    // Create the mesh subset, if specified    
    getMeshSubset
    (
        cellSetName,
        mesh,
        meshSubset
    );
}

forAll(activeCell, cellI)
{
    if
    (
        calcOnCellSet
        &&
        (meshSubset[cellI] < 1)
    )
    {
        activeCell[cellI] = false;
    }
}
