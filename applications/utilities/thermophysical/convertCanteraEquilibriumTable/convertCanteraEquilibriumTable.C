/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011-2012 OpenFOAM Foundation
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
    chemFoam

Description
    Solver for chemistry problems
    - designed for use on single cell cases to provide comparison against
      other chemistry solvers
    - single cell mesh created on-the-fly
    - fields created on the fly from the initial conditions

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "OFstream.H"
#include "scalarIOList.H"
#include "progressVariable.H"

#include "getVirtualSpeciesComposition.H"

#include "psiReactionThermo.H"
#include "SLGThermo.H"
#include "pimpleControl.H"
#include "CorrectPhi.H"
#include "fvOptions.H"
#include "thermoPhysicsTypes.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

scalarField readCanteraArray
(
    IFstream& fileStream, label fieldSize
)
{
    scalarField canteraArray(fieldSize,0);

    for(label i = 0; i < fieldSize; i++)
    {
        fileStream >> canteraArray[i];
    }

    return canteraArray;

}

int main(int argc, char *argv[])
{
    argList::noParallel();

    argList::addBoolOption
    (
        "writeOnlyTableSettings",
        "write only table settings (converts the old tables in new format)"
    );

    #include "setRootCase.H"

    const bool writeOnlyTableSettings  = args.optionFound("writeOnlyTableSettings");

    #include "createTime.H"

    scalar finalEndTime = runTime.endTime().value();

    #include "createSingleCellMesh.H"

    #include "readCanteraTableData.H"


    #include "createIOFields.H"


    #include "writeTableProperties.H"

    Info<< "Finised table conversion in = " << runTime.elapsedCpuTime() << " s"
        << "  ClockTime = " << runTime.elapsedClockTime() << " s"
        << nl << endl;

    Info << "End" << nl << endl;


    return(0);
}


// ************************************************************************* //
