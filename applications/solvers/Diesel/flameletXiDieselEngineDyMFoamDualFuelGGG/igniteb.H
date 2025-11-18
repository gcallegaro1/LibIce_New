bool isIgniting = false;

if
(
    runTime.value() >= ignitionTime
    &&
    runTime.value() <= ignitionTime+ignitionDuration
)
{
    isIgniting = true;
}

if (isIgniting)
{

    forAll(ignitionCells, icelli)
    {

        label ignCell = ignitionCells[icelli];
        Pout<< "Igniting cell " << ignCell;

        Pout<< " state :"
            << ' ' << b[ignCell]
            << ' ' << Xi[ignCell]
            << ' ' << Su[ignCell]
            << ' ' << mgb[ignCell]
            << endl;

        label curCellIndex = ignitionCells[icelli];

        bEqn.diag()[curCellIndex] +=
        (
            ignitionStrength*mesh.V()[curCellIndex]
           *rhou[curCellIndex]/ignitionDuration
        )/(b[curCellIndex] + 0.001);
    }

}
