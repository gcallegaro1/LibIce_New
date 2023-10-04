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


#include "interpolateXY.H"

#include "scalarIOList.H"

#include "OFstream.H"

#include "definedPSRTableFunctions.H"

#include "pdfFunctions.H"

#include "interpolation2DTable.H"



// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

scalarField readCanteraArray
(
    IFstream& fileStream, 
    label fieldSize, 
    const scalarField& eqvInterval, 
    const scalarField& tInterval, 
    const scalarField& pInterval,
    const scalarField& egrInterval
)
{
    scalarField canteraArray(fieldSize,0);

    Info << "Checking array" << endl;
    
    label curIndex = 0;
    
    forAll(pInterval, pi)
    {
        forAll(tInterval, ti)
        {
            forAll(eqvInterval, eqvi)
            {
                forAll(egrInterval, egri)
                {
                        
                    scalar p, T, eqv, EGR, Su;
                    //fileStream >> canteraArray[i];
                    fileStream >> p >> T >> eqv >> EGR >> Su;
                    Info << "p = " << p << ", T = " << T << ", eqv = " << eqv << ", EGR = " << EGR << ", Su = " << Su << endl;
                    if
                    (
                        pInterval[pi] == p
                        &&
                        tInterval[ti] == T
                        &&
                        eqvInterval[eqvi] == eqv
                        &&
                        egrInterval[egri] == EGR
                    )
                    {           
                        canteraArray[curIndex] = Su;  
                        curIndex++;              
                    }
                    else
                    {
                        FatalError
                            << " : Inconsistent order between array and exptected conditions " 
                            << "pTable = " << p << ", pInterval = " << pInterval[pi] << ";"
                            << "tTable = " << T << ", tInterval = " << tInterval[ti] << ";"
                            << "eqvTable = " << eqv << ", eqvInterval = " << eqvInterval[eqvi] << ";"                    
                            << "egrTable = " << EGR << ", egrInterval = " << egrInterval[egri] << ";"                    
                            << abort(FatalError);
                    
                    }
                }
            }
        }        
    
    }
    
    
    Info << "Field size is: " << fieldSize << endl;

/*
    for(label i = 0; i < fieldSize; i++)
    {
        scalar p, T, eqv, Su;
        //fileStream >> canteraArray[i];
        fileStream >> p >> T >> eqv >> Su;
        canteraArray[i] = Su;
        Info << "p = " << p << ", T = " << T << ", eqv = " << eqv << ", Su = " << Su << endl;
    }
*/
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


    Info<< "Finished table conversion in = " << runTime.elapsedCpuTime() << " s"
        << "  ClockTime = " << runTime.elapsedClockTime() << " s"
        << nl << endl;

//    Info << "Number of steps = " << runTime.timeIndex() << endl;
    Info << "End" << nl << endl;

    return(0);
}


// ************************************************************************* //
