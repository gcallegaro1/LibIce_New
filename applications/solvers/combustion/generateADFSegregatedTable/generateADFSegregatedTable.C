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
#include "psiReactionThermo.H"
#include "RASThermophysicalTransportModel.H"
#include "eddyDiffusivity.H"
#include "fluidThermophysicalTransportModel.H"
#include "psiReactionThermophysicalTransportModel.H"

#include "OFstream.H"
#include "IFstream.H"
#include "thermoPhysicsTypes.H"
//#include "basicMultiComponentMixture.H"
#include "cellModeller.H"

//#include "ODESystem.H"
//#include "psiChemistryModel.H"
//#include "TDACChemistryModel.H"

//#include "chemkinReader.H"


#include "BasicChemistryModel.H"
#include "chemistrySolver.H"
#include "progressVariable.H"

#include "getVirtualSpeciesComposition.H"

#include "interpolateXY.H"

#include "scalarIOList.H"

#include "OFstream.H"

#include "definedPSRTableFunctions.H"

#include "pdfFunctions.H"

#include "interpolation2DTable.H"
#include "liquidMixtureProperties.H"
#include "IFstream.H"
#include "OSspecific.H"

using namespace Foam;

//#include <boost/math/special_functions/beta.hpp>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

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

   // #include "createSingleCellMesh.H"

    fileName curCaseName = args.path()/"tableProperties";
    IFstream curCaseNameFile(curCaseName);
    // Check controlFile stream is OK
    if (!curCaseNameFile.good())
    {
        FatalErrorIn(args.executable())  << "Cannot read file tableProperties: " << curCaseName << exit(FatalError);
    }

    dictionary tableProperties(curCaseNameFile);

    IFstream chemistryTableProperties(args.path()/"constant/chemistryTableProperties");
    dictionary tableGenDict(chemistryTableProperties);

    #include "readTableData.H"
    #include "createIOFields.H"

    if(writeOnlyTableSettings)
    {
        Info << "Writing only table settings and then closing the application. TABLE NOT GENERATED" << endl;
        return(0);
    }

    label PSRTableSize = interpolatedC.size() * zInterval.size() * tInterval.size() * pInterval.size();

    Info << "Table will include " << PSRTableSize << " elements, "
            << ", pressure : " << pInterval.size()
            << ", temperature : " << tInterval.size()
            << ", mixture fraction : " << zInterval.size()
            << ", progress variable : " << interpolatedC.size() << endl;

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    label globalIndex = 0;

    Switch includeSegregation(true);

    if(includeSegregation)
    {
        #include "readSegregationData.H"


        tableProperties.remove("c2Values");
        tableProperties.remove("z2ValuesForPDF");

        tableProperties.add("c2Values", c2Interval);
        tableProperties.add("z2ValuesForPDF", z2Interval);

        fileName tableName = args.path()/"tableProperties";
        OFstream curTableNameFile(tableName);

        tableProperties.write(curTableNameFile, false);

        #include "makeSegregatedTableInterp.H"
        //#include "makeSegregatedTableInterp.v8.H"

        #include "writeSegregatedData.H"
    }


    Info<< "Finished table generation in = " << runTime.elapsedCpuTime() << " s"
        << "  ClockTime = " << runTime.elapsedClockTime() << " s"
        << nl << endl;

    Info << "End" << nl << endl;

    return(0);
}


// ************************************************************************* //
