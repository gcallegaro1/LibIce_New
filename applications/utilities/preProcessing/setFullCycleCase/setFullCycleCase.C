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
    Set a new (or and already existing) case for a fullCycle simulation
    from a user-specified input dictionary.
    
    // *** BASIC operations description
      
      The utility:
      
      a) checks if a fullCycle case folder already exist;
      b) if desired, creates the fullCycle case folder from an existing mesh;
      c) copies all files inside a setup folder into the fullCycle case folder;
      d) copies all files inside "0", "constant" and "system" sub-folders 
        (if present) of a specified setup folder into all available meshes
        between specifed star and end times.
        
    *** ADVANCED operations description
      
      The utility allows to:

      1) initialize available meshes within user-specified crank-angle intervals
         with multiple setup folders;

      2) edit any user-specified file inside the fullCycle case folder, 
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

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


#include "usefulFunctions.H"


int main(int argc, char *argv[])
{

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
        Info << "the utility will be run in TEST mode" << endl;
    }
    
    
    //- Create list of log file names
    wordList logFileNames(0);
    
    // * * * Read the basic dictionary to set the fullCycle case * * * //
    
    #include "readSetupDict.H"
    
    // * * * Create the fullCycleCase * * * //
    
    #include "createFullCycleCase.H"
    
    // * * * Edit all files before setting the fullCycle case * * * //
    
    #include "editFullCycleFiles.H"
    
    // * * * Copy all files and dictionaries to set the fullCycleCase * * * //
    
    #include "copyDataInFullCycleCase.H"
    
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
