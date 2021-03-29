/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Application
    laplacianFoam

Description
    Solves a simple Laplace equation, e.g. for thermal diffusion in a solid.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "simpleControl.H"
#include "zeroGradientFvPatchFields.H"
#include "engineTime.H"
#include "engineTopoChangerMesh.H"
#include "cellSet.H"
#include "crankConRod.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::validOptions.insert("set", "cellSetName");

    #include "setRootCase.H"

    #include "createEngineTime.H"
    #include "createEngineDynamicMesh.H"
    #include "createFields.H"

    simpleControl simple(mesh);

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nCalculating temperature distribution\n" << endl;

    scalarField setPCells(mesh.C().size());
    scalarField setTCells(mesh.C().size());
    labelList setCells(mesh.C().size());


    if(args.options().found("set"))
    {

        Info << "setting cells with fixed p and T" << endl;

        word cellSetName = word(IStringStream(args.options()["set"])());

        cellSet changingCellsSet(mesh, cellSetName);
        labelList changingCells = changingCellsSet.toc();

        Info << "Changing cells size = " << changingCells.size() << endl;


        boolList isChangingCell(mesh.C().size(), false);

        label nTrue = 0;
        forAll(changingCells, i)
        {
            isChangingCell[changingCells[i]] = true;
            solvedCells[changingCells[i]] = 1.0;
        }

        forAll(isChangingCell, celli)
        {
            if(isChangingCell[celli])
            {
                nTrue++;
            }
        }

        Info << "nTrue = " << nTrue << endl;

        label curCellIndex = 0;

        forAll(isChangingCell, celli)
        {

            if(!isChangingCell[celli])
            {
                setCells[curCellIndex] = celli;
                setPCells[curCellIndex] = p[celli];
                setTCells[curCellIndex] = T[celli];
                curCellIndex++;
            }
        }

        Info << "mesh size = " << mesh.C().size() << ", changing cells = " << changingCells.size() << ", curCellIndex = " << curCellIndex << endl;

        setPCells.setSize(curCellIndex);
        setTCells.setSize(curCellIndex);
        setCells.setSize(curCellIndex);

        Info << "set cells with fixed p and T" << endl;
    }


    if(!args.options().found("set"))
    {
        while (simple.loop(runTime))
        {
            Info<< "Time = " << runTime.timeName() << nl << endl;

            while (simple.correctNonOrthogonal())
            {
                solve
                (
                    fvm::ddt(TLaplacian) - fvm::laplacian(DT, TLaplacian)
                );

                solve
                (
                    fvm::ddt(pLaplacian) - fvm::laplacian(DP, pLaplacian)
                );

            }

            #include "write.H"

            Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
                << "  ClockTime = " << runTime.elapsedClockTime() << " s"
                << nl << endl;
        }
    }
    else
    {


        while (simple.loop(runTime))
        {
            Info<< "Time = " << runTime.timeName() << nl << endl;

            while (simple.correctNonOrthogonal())
            {

                fvScalarMatrix TEqn
                (
                    fvm::ddt(TLaplacian) - fvm::laplacian(DT, TLaplacian)
                );

                fvScalarMatrix pEqn
                (
                    fvm::ddt(pLaplacian) - fvm::laplacian(DP, pLaplacian)
                );

                Info << "Setting constratints" << endl;

                TEqn.setValues(setCells, setTCells);
                pEqn.setValues(setCells, setPCells);

                Info << "Constraints set" << endl;

                TEqn.solve();
                pEqn.solve();

                Info << "solved equations" << endl;

            }

            #include "write.H"

            Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
                << "  ClockTime = " << runTime.elapsedClockTime() << " s"
                << nl << endl;
        }

    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
