
if(useOpticalWindow)
{

    Info << "Finding cells in the optical window" << endl;

    labelList windowCellAddressing(0);

    forAll(mesh.C(), celli)
    {
        if
        (
            mesh.C()[celli].x() > xWinMin
            &&
            mesh.C()[celli].x() < xWinMax
            &&
            mesh.C()[celli].y() > yWinMin
            &&
            mesh.C()[celli].y() < yWinMax
            &&
            mesh.C()[celli].z() > zWinMin
            &&
            mesh.C()[celli].z() < zWinMax
        )
        {
            label curSize = windowCellAddressing.size();
            windowCellAddressing.setSize(curSize+1);
            windowCellAddressing[curSize] = celli;
        }

    }

    label nCells = windowCellAddressing.size();

    reduce(nCells, sumOp<scalar>());

    Info << "Found " << nCells << " in the optical window" << endl;


    IOobject sootCFDHeader
    (
        "sootCFD",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ
    );


    if(sootCFDHeader.typeHeaderOk<volScalarField>(true))
    {
        volScalarField sootCFD(sootCFDHeader, mesh);

        scalar sootMassInWindow = 0.0;

        forAll(windowCellAddressing, wci)
        {
            label curCell = windowCellAddressing[wci];
            sootMassInWindow += sootCFD[curCell] * rho[curCell] * mesh.V()[curCell];
        }


        reduce(sootMassInWindow, sumOp<scalar>());
        sootMassWindow << runTime.timeName() << "\t" << sootMassInWindow << endl;
    }

    IOobject sootFvHeader
    (
        "soot",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ
    );


    if(sootFvHeader.typeHeaderOk<volScalarField>(true))
    {
        volScalarField sootFv(sootFvHeader, mesh);

        scalar sootMassInWindow = 0.0;

        forAll(windowCellAddressing, wci)
        {
            label curCell = windowCellAddressing[wci];
            sootMassInWindow += sootFv[curCell] * rho[curCell] * mesh.V()[curCell];
        }

        reduce(sootMassInWindow, sumOp<scalar>());
        sootMassWindowFv << runTime.timeName() << "\t" << sootMassInWindow << endl;
    }


    {


        scalar totMassWindow = 0.0;

        forAll(windowCellAddressing, wci)
        {
            label curCell = windowCellAddressing[wci];
            totMassWindow += rho[curCell]*mesh.V()[curCell];
        }

        reduce(totMassWindow, sumOp<scalar>());

        volScalarField Ytot = 0.0 * Z;

        for(label kk = 0; kk < Y.size(); kk++)
        {
            Ytot += Y[kk];
        }

        scalar cylMassWindow = 0;

        forAll(windowCellAddressing, wci)
        {
            label curCell = windowCellAddressing[wci];
            cylMassWindow += rho[curCell]*mesh.V()[curCell]*Ytot[curCell];
        }

        reduce(cylMassWindow, sumOp<scalar>());

        label curFile = 0;

        scalarField YoutputMassWindow(outputSpeciesToGet.size(), 0.0);

        forAll(windowCellAddressing, wci)
        {
            label curCell = windowCellAddressing[wci];

            for(label kk = 0; kk < outputSpeciesToGet.size(); kk++)
            {
                YoutputMassWindow[kk] += rho[curCell]*Y[outputSpeciesIndexes[kk]][curCell]*mesh.V()[curCell];
            }

        }

        reduce(YoutputMassWindow, sumOp<scalarField>());

        forAll(speciesMass, kk)
        {

            {
                speciesMassWindow[curFile] << runTime.timeName() << "\t" << YoutputMassWindow[kk]/(cylMassWindow+SMALL) << endl;
                speciesTotMassWindow[curFile] << runTime.timeName() << "\t" << YoutputMassWindow[kk] << endl;

                curFile++;

            }
        }


    }

}
