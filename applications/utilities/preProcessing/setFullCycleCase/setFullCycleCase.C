/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 1991-2005 OpenCFD Ltd.
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM; if not, write to the Free Software Foundation,
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

Application
    setFullCycleCase

Description
    Set all cycles that the user would like to simulate inside the selected fullCycleCase
    from a user-specified input dictionary.
    
    // *** BASIC operations description
      
        The initialization is performed from the folder called "caseSetupName" and 
        it covers the number of cycles specified in "nTotCycles" entry. 
        It requires as many "cycle_X" dictionaries as "nTotCycles - 1" value.

        Depending on the specified options inside each "cycle_X" dictionary it is possible to:
        a) Syncronize the mesh with respect to the standard or a user-defined mesh folder.
        b) Initialize the case similarly to a previous cycle.
        c) Clean all startTime folders, before performing the setup of each mesh case.
        d) Copy a list of files and folders form the "caseSetupName" folder.
        
        For each mesh type ("case", "closedExhaust" and "closedIntake") it is possible 
        to perform the setup by copying files from an ordered list of setup folders, 
        which have to be positioned inside "caseSetupName" folder.
        Each setup operation can be performed within user-specified crank-angle intervals.
        This utilities copies all files inside "0", "constant" and "system" sub-folders 
        (if present) of each user-specified folder into all available meshe of typeI 
        ("caseXXX", "closedExhaust_XXX" or "closedIntake_XXX") in between 
        user-defined "startTime" and "endTime".

    *** ADVANCED operations description
      
      The utility allows also to:

      1) edit any user-specified file inside the fullCycleCase folder, 
         by defining a specific dictionary for each file that is needed to be edited.
         More dictionaries can be user-defined for the same file name ONLY in case
         files with the same name but different paths needed to be modified.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"

#include "argList.H"
#include "OFstream.H"
#include "IFstream.H"
#include "timeSelector.H"
#include "entry.H"
#include "primitiveEntry.H"
#include "stringListOps.H"
#include "regIOobject.H"
#include "TimeFunction1.H"
#include "dictionaryEntry.H"
#include "primitiveEntry.H"
#include "Table.H" 
#include "linearInterpolationWeights.H"
#include "Function1.H"

#include <sys/types.h>
#include <sys/stat.h>
#include <iostream>
#include <string>
#include <dirent.h>
#include <vector>
#include <fstream>
#include <iomanip>
#include <math.h>

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


#include "usefulFunctions.H"


int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Utility to set all cycles for a multi-cycles simulations of "
        "reciprocating engines over multiple dynamic/static meshes. "
        "The setup is performed from a user-specified input dictionary. "
    );
    
    timeSelector::addOptions();

    argList::addBoolOption
    (
        "test",
        "displays only the commands but does not run them"
    );
    
    argList::addBoolOption
    (
        "debug",
        "show additional outputs for debug"
    );

    argList::addBoolOption
    (
        "clean",
        "remove the case directory"
    );

    argList::validArgs.append("dict");
    argList args(argc, argv);
   
    const bool test = args.optionFound("test");
    const bool debug  = args.optionFound("debug");
    const bool removeCases = args.optionFound("clean");

    if(test)
    {
        Info << "The utility will be run in TEST mode" << endl;
    }
    
    
    //- Create list of log file names
    wordList logFileNames(0);
    
    // * * * Read the basic dictionary to set the fullCycle case * * * //
    
    #include "readSetupDict.H"
    
    // * * * Syncronize the mesh of each cycle to initialize * * * //
    
    #include "syncrCyclesMesh.H"
    
    // * * * Edit all files before setting the fullCycle case * * * //
    
    #include "editFullCycleFiles.H"
    
    // * * * Copy all files and dictionaries to set each cycle * * * //
    
    #include "copyDataInCycles.H"
    
    //- Remove log files
    
    if(purgeLogFiles)
    {
        forAll(logFileNames, i)
        {
            Info << "removing file " << logFileNames[i] << endl;
            string rmLog = "rm " + logFileNames[i];
            system(rmLog); 
        }
    }

    Info<< "End\n" << endl;


    return 0;
}


// ************************************************************************* //
