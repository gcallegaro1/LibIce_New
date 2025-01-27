/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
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
    moveEngineSTL

Description
    Move and deform an engine STL surface.

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "DynamicList.H"
#include "engineSTLChanger.H"


//OLD --->>>
#include "fvCFD.H"
#include "IFstream.H"
#include "OFstream.H"

#include<fstream>
#include<iomanip>
#include<math.h>
#include <string>
#include <vector>
#include <dirent.h>

#include <sys/types.h>  //<------ CHECK!! in options
#include <sys/stat.h>   //<------ CHECK!! in options

#include "miscellaneousFunctions.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{ 
    argList::addNote
    (
        //ADD a description of the utility <-------
        "Move and deform an engine STL surface."
    );
    
    argList::addBoolOption
    (
        "debug",
        "show additional outputs for debug"
    );

    argList::addBoolOption
    (
        "writeOnlyCommands",
        "write only the commands, without executing them"
    );
    
    argList::addOption
    (
        "cycleDuration",
        "scalar",
        "duration of the engine cycle for which the engine STL surface will be used (e.g. '720' for 4-stroke, '360' for 2-stroke). Default = 720 CAD"
    );
    
    argList::addOption
    (
        "crankAngle",
        "scalar",
        "desired value of X crank angle [deg] to move all parts of the engine STL surface"
    );
    
    argList::addOption
    (
        "keepOpenValveTypes",
        "'(type1 .. typeN)'",
        "List of desired engine valves types that must be kept open "
        "(e.g.: '(intake generic injector)')"
    );
    
    argList::addOption
    (
        "keepClosedValveTypes",
        "'(type1 .. typeN)'",
        "List of desired engine valves types that must be closed "
        "(e.g.: '(exhaust injector)')"
    );
    
    argList::addBoolOption
    (
        "manualDeformation",
        "apply user-defined movements to all parts of the engine STL surface"
    );
    
    argList::addBoolOption
    (
        "translateCrankConRodPistonSTL",
        "translate each crankConRodPiston STL surface of a desired value, expressed as absolute piston displacement in [m] inside its own dictionary."
    );
    
    argList::addBoolOption
    (
        "translateEngineValveSTL",
        "translate each engineValve STL surface of a desired value, expressed as absolute displacement (from valve seat) in [m] inside its own dictionary."
    );
    
    argList::addBoolOption
    (
        "translateEnginePortSTL",
        "translate each non-static enginePort STL surface of a desired value, expressed as absolute displacement in [m] inside its own dictionary."
    );
    
    argList::addBoolOption
    (
        "calculateCR",
        "create two engine STL surfaces, one *_TDC and one *_BDC, for the compression-ratio (CR) calculation."
    );
    

    argList::validArgs.append("input surface file name");
    argList::validArgs.append("output surface file name");

    #include "setRootCase.H"
 
    const fileName originalFileName = args[1];
    fileName modifiedFileName = args[2];
    
    //- Create original triSurface file
    const triSurface originalEngineSTL(originalFileName);
    
    //- Define and read cycle duration (default, 720 CAD)
    scalar cycleDuration = 720.0;
    const bool readCycleDuration = args.optionReadIfPresent("cycleDuration", cycleDuration);
    
    #include "createEngineSTLChanger.H"
        
    const bool debug = args.optionFound("debug");    
    const bool writeOnlyCommands = args.optionFound("writeOnlyCommands");
    const bool manualDeformation = args.optionFound("manualDeformation");
    const bool translatePistonsByUser = args.optionFound("translateCrankConRodPistonSTL");
    const bool translateValvesByUser = args.optionFound("translateEngineValveSTL");
    const bool translatePortsByUser = args.optionFound("translateEnginePortSTL");
    const bool calculateCR = args.optionFound("calculateCR");
 
    //- Define and read crankAngle
    scalar crankAngle = -1.0;
    const bool readCrankAngle = args.optionReadIfPresent("crankAngle", crankAngle);
    
    
    //- Preliminary checks    
    if(readCrankAngle)
    {
        if(crankAngle < 0.0)
        {
            FatalErrorIn(args.executable())
                << "Supplied negative crankAngle value. Please specify "
                   "only a value GREATER or EQUAL to 0." << nl << nl
                << exit(FatalError);
        }
        
        if(manualDeformation || calculateCR)
        {
            FatalErrorIn(args.executable())
                << "Too many options supplied, please specify "
                   "only ONE option between:" << nl << nl
                << "    -crankAngle" << nl 
                << "    -manualDeformation"<< nl
                << "    -calculateCR"<< nl << nl
                << exit(FatalError);
        }
    
        if(translatePistonsByUser)
        {
            FatalErrorIn(args.executable())
                << "Can NOT apply translateCrankConRodPistonSTL option. Please specify:" << nl << nl
                << "    -manualDeformation option" << nl << nl
                << "to translate the pistons STL surfaces of a user-defined value." << nl << nl
                << exit(FatalError);
        }
        
        if(translateValvesByUser)
        {
            FatalErrorIn(args.executable())
                << "Can NOT apply translateEngineValveSTL option. Please specify:" << nl << nl
                << "    -manualDeformation option" << nl << nl
                << "to translate the valves STL surfaces of a user-defined value." << nl << nl
                << exit(FatalError);
        }
        
        if(translatePortsByUser)
        {
            FatalErrorIn(args.executable())
                << "Can NOT apply translateEnginePortSTL option. Please specify:" << nl << nl
                << "    -manualDeformation option" << nl << nl
                << "to translate the ports STL surfaces of a user-defined value." << nl << nl
                << exit(FatalError);
        }
    
    }
    
    if(manualDeformation)
    {
        if(calculateCR)
        {
            FatalErrorIn(args.executable())
                << "Too many options supplied, please specify "
                   "only ONE option between:" << nl << nl
                << "    -crankAngle" << nl 
                << "    -manualDeformation"<< nl
                << "    -calculateCR"<< nl << nl
                << exit(FatalError);
        }
    }
    
    if(readCycleDuration)
    {
        cycleDuration = roundScalar(cycleDuration,1,debug);
        Info << "--------------------------------" << nl << endl;
        Info << "    Specified engine cycle duration = " 
             << cycleDuration << " [CAD]" << nl << endl;
    }
    else
    {
        Info << "--------------------------------" << nl << endl;
        Info << "    Default engine cycle duration = " 
             << cycleDuration << " [CAD]" << nl << endl;
    }
        
    
    //- Define pistons STL features of crankConRod type
    #include "defineCrankConRodPistonSTLFeatures.H"
    
    //- Define engine valves STL features
    #include "defineEngineValveSTLFeatures.H"
    
    //- Define engine ports STL features
    #include "defineEnginePortSTLFeatures.H"



    // *  *  *  *  * MOVE engineSTL *  *  *  *  * //
    
    // Final surface
    triSurface movedEngineSTLSurf;
    
    // Additional final surface, in case of "calculateCR" option
    fileName modifiedFileNameBis;
    triSurface movedEngineSTLSurfBis;
    
    if(readCrankAngle)
    {
        Info << "--------------------------------" << nl << endl;
        Info << "    Moving all parts of the engine STL surface at crank-angle = " 
             << crankAngle << " [deg]" << nl << nl << endl;
        
        //- Define engineValveSTL types to keep opened.
        wordList keepOpenValveTypesList(0);
        
        if (args.optionReadIfPresent("keepOpenValveTypes", keepOpenValveTypesList))
        {
            Info << "---> The following valve types will be kept open: " << keepOpenValveTypesList << nl << endl;
        }
        else
        {
            Info << "---> To NO valve type will be imposed to stay open." << nl << endl;
        }
        
        //- Define engineValveSTL types to keep closed.
        wordList keepClosedValveTypesList(0);
        
        if (args.optionReadIfPresent("keepClosedValveTypes", keepClosedValveTypesList))
        {
            Info << "---> The following valve types will be kept closed: " << keepClosedValveTypesList << nl << endl;
        }
        else
        {
            Info << "---> To NO valve type will be imposed to stay closed." << nl << endl;
        }
        
        //- Move the STL
        movedEngineSTLSurf = engineSTL.moveEngineSTL
                                        (
                                            crankAngle,
                                            keepOpenValveTypesList,
                                            keepClosedValveTypesList
                                        );
    }
    else if(manualDeformation)
    {
        Info << "--------------------------------" << nl << endl;
        Info << "    Manual movement of all parts of the engine STL surface, according to user preferences." << nl << nl << endl;
        
        movedEngineSTLSurf = engineSTL.manualMoveEngineSTL
                                        (
                                            valvesToManualMove,
                                            valvesUserDefDisplacement,
                                            pistonsToManualMove,
                                            pistonsUserDefDisplacement,
                                            portsToManualMove,
                                            portsUserDefDisplacement
                                        );
    }
    else if(calculateCR)
    {
        std::string stringFileName(modifiedFileName);
        std::size_t foundSTLSuffix = stringFileName.find(".");
        std::string stringSTLExtension = stringFileName.substr(foundSTLSuffix+1);
        std::string stringSTLName = stringFileName.substr(0,foundSTLSuffix);
        
        if(stringSTLExtension == "stl")
        {
            modifiedFileName = stringSTLName+"_TDC.stl";
            modifiedFileNameBis = stringSTLName+"_BDC.stl";
        }
        else
        {
            FatalErrorIn(args.executable())
                << "Invalid output surface file name. Please specify "
                   "a name WITHOUT intermediate dots, except for its extension '.stl'" << nl << nl
                << exit(FatalError);
        }
        
        //- Create engine STL with closed valves and pistons at TDC
        Info << "--------------------------------" << nl << endl;
        Info << "    Creating engine STL with closed valves and pistons at TDC." << nl << nl << endl;
        
        movedEngineSTLSurf = engineSTL.closedValvPistTDCEngineSTL();
        
        //- Create engine STL with closed valves and pistons at BDC
        Info << nl << "--------------------------------" << nl << endl;
        Info << "    Creating engine STL with closed valves and pistons at BDC." << nl << nl << endl;
        
        movedEngineSTLSurfBis = engineSTL.closedValvPistBDCEngineSTL();
    }
    else
    {
        FatalErrorIn(args.executable())
                << "No options supplied for crankAngle value, manualDeformation, or calculateCR. Please specify:" << nl << nl
                << "    -crankAngle option" << nl 
                << "    OR" << nl 
                << "    -manualDeformation option"<< nl 
                << "    OR" << nl 
                << "    -calculateCR option"<< nl << nl
                << exit(FatalError);
    }
    
    
    
    // *  *  *  *  * Final operations and writing *  *  *  *  * //
    
    //- Merge all common points and do some checks
    movedEngineSTLSurf.cleanup(true);
    
    if(calculateCR)
    {
        movedEngineSTLSurfBis.cleanup(true);
    }
    
    //- Write
    Info << "--------------------------------" << nl << endl;
    Info << "    Writing : " << modifiedFileName << nl << endl;
    
    movedEngineSTLSurf.write(modifiedFileName);
    
    if(calculateCR)
    {
        Info << "    Writing : " << modifiedFileNameBis << nl << endl;
        
        movedEngineSTLSurfBis.write(modifiedFileNameBis);
    }
    
    Info<< "--------------------------------" << nl << endl;

    Info<< "End\n" << endl;

    return(0);

}


// ************************************************************************* //
