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
    moveEngineSurfRefSTL

Description
    Move and deform STL surfaces used as refinement regions for engines.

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
        "Move and deform STL surfaces used as "
        "refinement regions for engines."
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
        "duration of the engine cycle for which the STL surfaces will be used (e.g. '720' for 4-stroke, '360' for 2-stroke). Default = 720 CAD"
    );
    
    argList::addOption
    (
        "crankAngle",
        "scalar",
        "desired value of X crank angle [deg] to move all parts of each STL surface"
    );
    
    argList::addOption
    (
        "keepOpenValveTypes",
        "'(type1 .. typeN)'",
        "List of desired sub-regions of valve-type that must be kept open "
        "(e.g.: '(intake generic injector)')"
    );
    
    argList::addOption
    (
        "keepClosedValveTypes",
        "'(type1 .. typeN)'",
        "List of desired sub-regions of valve-type that must be closed "
        "(e.g.: '(exhaust injector)')"
    );
    
    argList::addBoolOption
    (
        "manualDeformation",
        "apply user-defined movements to all parts of each STL surface"
    );
    
    argList::addBoolOption
    (
        "translateCrankConRodPistonSTL",
        "translate each crankConRodPiston STL surface sub-region of a desired value, "
        "expressed as absolute piston displacement in [m] inside its own dictionary."
    );
    
    argList::addBoolOption
    (
        "translateEngineValveSTL",
        "translate each engineValve STL surface sub-region of a desired value, "
        "expressed as absolute displacement (from valve seat) in [m] inside its own dictionary."
    );
    
    argList::addBoolOption
    (
        "translateEnginePortSTL",
        "translate each non-static enginePort STL surface sub-region of a desired value, "
        "expressed as absolute displacement in [m] inside its own dictionary."
    );
    
    argList::addBoolOption
    (
        "avoidMotionIfTargetExists",
        "avoid deformation of a single STL, "
        "if already existing at target path."
    );
    

    argList::validArgs.append("path including all input surfaces");
    argList::validArgs.append("path for all output surfaces");

    #include "setRootCase.H"
 
    //- Create paths for triSurface files
    const fileName originalSurfPath = args[1];
    const fileName modifiedSurfPath = args[2];
    
    
    //- Define and read cycle duration (default, 720 CAD)
    scalar cycleDuration = 720.0;
    const bool readCycleDuration = args.optionReadIfPresent("cycleDuration", cycleDuration);
    
    
    //- Create:
    //  -) engineSurfRefSTLList, including the list of all user-defined STL surfaces
    //  -) modifiedFileNameList, including the list of the modified STL surfaces to write
    #include "createEngineSTLChangerList.H"
    
    const bool debug = args.optionFound("debug");    
    const bool writeOnlyCommands = args.optionFound("writeOnlyCommands");
    const bool manualDeformation = args.optionFound("manualDeformation");
    const bool translatePistonsByUser = args.optionFound("translateCrankConRodPistonSTL");
    const bool translateValvesByUser = args.optionFound("translateEngineValveSTL");
    const bool translatePortsByUser = args.optionFound("translateEnginePortSTL");
    const bool avoidMotionIfTargetExists = args.optionFound("avoidMotionIfTargetExists");

 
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
        
        if(manualDeformation)
        {
            FatalErrorIn(args.executable())
                << "Too many options supplied, please specify "
                   "only ONE option between:" << nl << nl
                << "    -crankAngle" << nl 
                << "    -manualDeformation" << nl << nl
                << exit(FatalError);
        }
    
        if(translatePistonsByUser)
        {
            FatalErrorIn(args.executable())
                << "Can NOT apply translateCrankConRodPistonSTL option. Please specify:" << nl << nl
                << "    -manualDeformation option" << nl << nl
                << "to translate the pistons STL surfaces sub-regions of a user-defined value." << nl << nl
                << exit(FatalError);
        }
        
        if(translateValvesByUser)
        {
            FatalErrorIn(args.executable())
                << "Can NOT apply translateEngineValveSTL option. Please specify:" << nl << nl
                << "    -manualDeformation option" << nl << nl
                << "to translate the valves STL surfaces sub-regions of a user-defined value." << nl << nl
                << exit(FatalError);
        }
        
        if(translatePortsByUser)
        {
            FatalErrorIn(args.executable())
                << "Can NOT apply translateEnginePortSTL option. Please specify:" << nl << nl
                << "    -manualDeformation option" << nl << nl
                << "to translate the ports STL surfaces sub-regions of a user-defined value." << nl << nl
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
    
    //- Debug
    Info << "engineSurfRefSTLList size = " << engineSurfRefSTLList.size() << endl;
    forAll(engineSurfRefSTLList, surfI)
    {
        Info << "engineSurfRefSTLList engineValveSTL size = " << engineSurfRefSTLList[surfI].engineValveSTL().size() << endl;
    }
    
        
    //- Loop over all user-defined STL surfaces
    forAll(engineSurfRefSTLList, surfI)
    {
        Info << "--------------------------------" << nl << endl;
        Info << "    N." << surfI << " --> user-defined STL surface called '" 
             << engineSurfRefSTLNameList[surfI] << "'" << nl << endl;
        
        bool manipulateSurfI = true;
        
        if(avoidMotionIfTargetExists)
        {
            //- Check if surfI file already exists inside target path
            bool targetSurfFileExists = fileExist(modifiedFileNameList[surfI]);
            
            if(targetSurfFileExists)
            {
                Info << "    ---> The STL surface file is already available at target path '" 
                     << modifiedFileNameList[surfI] 
                     << "', hence it will NOT be GENERATED as flag 'avoidMotionIfTargetExists' is ACTIVE!"
                     << nl << endl;
                     
                manipulateSurfI = false;
            }
        }
         
        if(manipulateSurfI)
        {        
            //- Define pistons STL features of crankConRod type
            #include "defineCrankConRodPistonSTLFeatures.H"
            
            //- Define engine valves STL features
            #include "defineEngineValveSTLFeatures.H"
            
            //- Define engine ports STL features
            #include "defineEnginePortSTLFeatures.H"



            // *  *  *  *  * MOVE surfI *  *  *  *  * //
            
            // Final surface
            triSurface movedEngineSTLSurf;
            
            if(readCrankAngle)
            {
                Info << "    --------------------------------" << nl << endl;
                Info << "    Moving all parts of the user-defined STL surface at crank-angle = " 
                     << crankAngle << " [deg]" << nl << nl << endl;
                
                //- Define engineValveSTL types to keep opened.
                wordList keepOpenValveTypesList(0);
                
                if (args.optionReadIfPresent("keepOpenValveTypes", keepOpenValveTypesList))
                {
                    Info << "---> The following sub-regions of valve-type will be kept open: " << keepOpenValveTypesList << nl << endl;
                }
                else
                {
                    Info << "---> To NO sub-regions of valve-type will be imposed to stay open." << nl << endl;
                }
                
                //- Define engineValveSTL types to keep closed.
                wordList keepClosedValveTypesList(0);
                
                if (args.optionReadIfPresent("keepClosedValveTypes", keepClosedValveTypesList))
                {
                    Info << "---> The following sub-regions of valve-type will be kept closed: " << keepClosedValveTypesList << nl << endl;
                }
                else
                {
                    Info << "---> To NO sub-regions of valve-type will be imposed to stay closed." << nl << endl;
                }
                
                //- Move the STL
                movedEngineSTLSurf = engineSurfRefSTLList[surfI].moveEngineSTL
                                                                    (
                                                                        crankAngle,
                                                                        keepOpenValveTypesList,
                                                                        keepClosedValveTypesList
                                                                    );
            }
            else if(manualDeformation)
            {
                Info << "    --------------------------------" << nl << endl;
                Info << "    Manual movement of all parts of the user-defined STL surface, according to user preferences." << nl << nl << endl;
                
                movedEngineSTLSurf = engineSurfRefSTLList[surfI].manualMoveEngineSTL
                                                                    (
                                                                        valvesToManualMove,
                                                                        valvesUserDefDisplacement,
                                                                        pistonsToManualMove,
                                                                        pistonsUserDefDisplacement,
                                                                        portsToManualMove,
                                                                        portsUserDefDisplacement
                                                                    );
            }
            else
            {
                FatalErrorIn(args.executable())
                        << "No options supplied for crankAngle value or manualDeformation. Please specify:" << nl << nl
                        << "    -crankAngle option" << nl 
                        << "    OR" << nl 
                        << "    -manualDeformation option" << nl << nl
                        << exit(FatalError);
            }
            
            
            
            // *  *  *  *  * Final operations and writing *  *  *  *  * //
            
            //- Merge all common points and do some checks
            movedEngineSTLSurf.cleanup(true);
            
            //- Write
            Info << "    --------------------------------" << nl << endl;
            Info << "    Writing : " << modifiedFileNameList[surfI] << nl << endl;
            
            movedEngineSTLSurf.write(modifiedFileNameList[surfI]);
        }
    }
    
    Info<< "--------------------------------" << nl << endl;

    Info<< "End\n" << endl;

    return(0);

}


// ************************************************************************* //
