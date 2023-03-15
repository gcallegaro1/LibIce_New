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
    magU

Description
    Calculates and writes the scalar magnitude of the velocity
    field U for each time

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "multiCycleEngineTime.H"
#include "IFstream.H"
#include "OFstream.H"

#include "graph.H" //<------ CHECK!! in options

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

label runCommand(const string& cmd, const bool& test)
{

    if(test)
    {
        Info << "Running " << cmd << endl;
        return 0;
    }
    else
    {
        Info << "no test" << endl;
        Info << "Running " << cmd << endl;
        label kk = system(cmd);
        return kk;
    }

}


//- Check if 'timeVal' is inside 'timeList':
void inTimeListCheck(const scalarList& timeList, scalar& timeVal, word timeListName = "", bool onlyWarning = false)
{
    bool foundTime = false;
    
    forAll(timeList, timeI)
    {
        if
        (
            timeVal < (timeList[timeI]+1e-3)
            &&
            timeVal > (timeList[timeI]-1e-3)
        )
        {
            timeVal = timeList[timeI];
            foundTime = true;
            break;
        } 
    }
    
    if(!foundTime)
    {
        if(onlyWarning)
        {
            Info << "   --> Warning! Combustion solver stop time = " << timeVal << " [CAD] is not present in '" 
                << timeListName 
                << "' list, hence the full-cycle simulation will end with the combustion solver."<< endl;
        }
        else
        {
            FatalErrorIn
                (
                    "runMultiCycleCase.C"
                )   << "    --> " << timeVal << " not found in '" << timeListName << "' list of engineControlDict dictionary. " << nl
                    << "        Available times are: " << timeList
                    << abort(FatalError);
        }
    }
    
    return;
}


int main(int argc, char *argv[])
{

    timeSelector::addOptions();

    argList::addBoolOption
    (
        "test",
        "displays only the commands but does not run them"
    );

    #include "setRootCase.H"

    const bool test = args.optionFound("test");

    #include "createFullCyclesTime.H"

    Switch parallelRun = engineControlDict.lookup("parallelRun");

/*
    Switch parallelHosts(false);

    word hostsFileName("");

    if(engineControlDict.found("parallelHosts"))
    {
        parallelHosts = Switch(engineControlDict.lookup("parallelHosts"));
        hostsFileName = word(engineControlDict.lookup("hostsFileName"));
    }
*/

     Switch hostFile(engineControlDict.lookupOrDefault("useHostFile",false));

     word hostName("");

     if(hostFile)
     {
         hostName = word(engineControlDict.lookup("hostFileName"));
     }

    scalarField casesToInitialize(0);

    if(engineControlDict.found("setInitialConditions"))
    {
        casesToInitialize =
        scalarField(engineControlDict.lookup("setInitialConditions"));
    }

    boolList setTheFields(engineCycles.nMeshes(), false);

    for(label iMesh = 0; iMesh < engineCycles.nMeshes(); iMesh++)
    {
        scalar caseStartTime = engineCycles.startTimes()[iMesh];
        for(label iCase = 0; iCase <  casesToInitialize.size(); iCase++)
        {
            if(caseStartTime == casesToInitialize[iCase])
            {
                setTheFields[iMesh] = true;
            }
        }
    }

    label np = 0;

    if(parallelRun)
    {
        np = readScalar(engineControlDict.lookup("numberOfSubDomains"));
    }

    Switch wallFilmSimulation("off");
    if(engineControlDict.found("wallFilmSimulation"))
    {
        wallFilmSimulation =
            Switch(engineControlDict.lookup("wallFilmSimulation"));
    }

    Switch forceLagrangianInMapping("off");
    if(engineControlDict.found("forceLagrangianMapping"))
    {
        forceLagrangianInMapping =
            Switch(engineControlDict.lookup("forceLagrangianMapping"));
    }

    word mapMethod("interpolate");
    if(engineControlDict.found("mapMethod"))
    {
        mapMethod = word(engineControlDict.lookup("mapMethod"));
    }

    word fieldMapperName("engineMapFields");
    if(engineControlDict.found("fieldsMapperName"))
    {
        fieldMapperName = word(engineControlDict.lookup("fieldsMapperName"));
    }

    word decomposeUtilityName("decomposePar");
    if(engineControlDict.found("decomposeUtilityName"))
    {
        decomposeUtilityName = word(engineControlDict.lookup("decomposeUtilityName"));
    }

    word reconstructUtilityName("reconstructPar");
    if(engineControlDict.found("reconstructUtilityName"))
    {
        reconstructUtilityName = word(engineControlDict.lookup("reconstructUtilityName"));
    }
    
    #include "readCombustionSolverFeatures.H"

    for(label iCycle = 0; iCycle < engineCycles.nCycles(); iCycle++)
    {
        for(label iMesh = 0; iMesh < engineCycles.nMeshes(); iMesh++)
        {

            scalar caseStartTime =
                engineCycles.startTimes()[iMesh] + iCycle*720;

            if(caseStartTime >= engineCycles.multiCycleStartTime())
            {

                // if necessary, run setFields

                if(setTheFields[iMesh] == true)
                {
                    string cmd;
                    
                    /*
                    //- OLD RECONSTRUCT STRING --> Now the case is not decomposed
                    #include "createReconstructString.H"

                    Info << "Running " << cmd << endl;

                    label if1 = runCommand(cmd, test);

                    if(if1 != 0)
                    {
                        Info<< "Error, solver aborted at " << cmd
                            << " aborted" << endl;
                        return 1;
                    }
                    */

                    cmd = "";

                    #include "createSetFieldsString.H"

                    label if2 = runCommand(cmd, test);
                    if(if2 != 0)
                    {
                        Info<< "Error, solver aborted at "
                            << cmd << " aborted" << endl;
                        return 1;
                    }


                    /*
                    //- OLD DECOMPOSE STRING --> Now done before starting the solver, after steFields and other stuff
                    cmd = "";

                    #include "decomposeAgainTheSameCase.H"

                    Info << "Running " << cmd << endl;

                    label if3 = runCommand(cmd, test);
                    if(if3 != 0)
                    {
                        Info << "Error " << cmd << "aborted" << endl;
                        return 1;
                    }
                    */

                }

                // then run the specified solver on the current case

                word solverName = engineControlDict.lookup("solverName");
                
                #include "checkCombustionSolver.H"
                
                if(combustionSolverOn)
                {                   
                    solverName = combustionSolverName;
                    
                    if(combustionSolverWasOff)
                    {
                        //-- Do only when the combustion solver was not already active
                        #include "initFieldsForCombustion.H"
                    }
                }               

                bool isLastCase = false;
                if(iCycle == engineCycles.nCycles()-1)
                {
                    isLastCase = true;
                    if(iMesh != engineCycles.nMeshes()-1)
                    {
                        isLastCase = false;
                    }
                }
                
                if(parallelRun)
                {
                    string cmd;
                    #include "createNewDecomposeString.H"
                }
                
                string cmd;
                #include "createSolverString.H"

                Info << "Running " << cmd << endl;

                label i1 = runCommand(cmd, test);
                if(i1 != 0)
                {
                    Info << "Error, solver aborted at "
                        << cmd << " aborted" << endl;
                    return 1;
                }

                Info<< "MultiCycle ExecutionTime = "
                    << engineCycles.elapsedCpuTime() << " s"
                    << "  ClockTime = "
                    << engineCycles.elapsedClockTime() << " s"
                    << nl << endl;

                if(!isLastCase)
                {
                    cmd = "";

                    Info << "Reconstructing the last case" << endl;

                    #include "createReconstructString.H"

                    Info << "Running " << cmd << endl;

                    label i2 = runCommand(cmd, test);
                    if(i2 != 0)
                    {
                        Info<< "Error, solver aborted at "
                            << cmd << " aborted" << endl;
                        return 1;
                    }

                    Info << "Field mapping" << endl;

                    cmd = "";

                    #include "createMapFieldsString1Proc.H"

                    Info << "Running " << cmd << endl;

                    label i3 = runCommand(cmd, test);
                    if(i3 != 0)
                    {
                        Info << "Error " << cmd << "aborted" << endl;
                        return 1;
                    }
                    
                    if(combustionSolverOn)
                    {
                        cmd = "";
                        #include "copyUniformFolder.H"
                    }

                    if(wallFilmSimulation)
                    {
                        cmd = "";
                        #include "createFiniteAreaFields.H"
                    }

                    cmd = "";


                    // copy cellMotionU from the init/0 folder
                    #include "createCopyCMUString.H"

                    Info << "Running " << cmd << endl;

                    label i4 = runCommand(cmd, test);
                    if(i4 != 0)
                    {
                        Info << "Error " << cmd << "aborted" << endl;
                        return 1;
                    }
                    
                    /*
                    //- OLD DECOMPOSE STRING --> Now done before starting the solver, after steFields and other stuff
                    cmd = "";

                    #include "createDecomposeString.H"

                    Info << "Running " << cmd << endl;

                    label i5 = runCommand(cmd, test);
                    if(i5 != 0)
                    {
                        Info << "Error " << cmd << "aborted" << endl;
                        return 1;
                    }
                    */
                    
                    cmd = "";

                    // remove the processor* subfolders
                    #include "createRemoveProcessorsString.H"

                    Info << "Running " << cmd << endl;

                    label i6 = runCommand(cmd, test);
                    if(i6 != 0)
                    {
                        Info << "Error " << cmd << "aborted" << endl;
                        return 1;
                    }

                }
                else
                {

                    // it is the last case, so reconstruct it but do not run
                    // mapFields

                    cmd = "";

                    Info << "Reconstructing the last case" << endl;

                    #include "createReconstructString.H"

                    Info << "Running " << cmd << endl;

                    label i2 = runCommand(cmd, test);
                    if(i2 != 0)
                    {
                        Info<< "Error, solver aborted at "
                            << cmd << " aborted" << endl;
                        return 1;
                    }

                    cmd = "";

                    // remove the processor* subfolders
                    #include "createRemoveProcessorsString.H"

                    Info << "Running " << cmd << endl;

                    label i3 = runCommand(cmd, test);
                    if(i3 != 0)
                    {
                        Info << "Error " << cmd << "aborted" << endl;
                        return 1;
                    }

                    Info << "Finished running the complete simulation" << endl;
                    return (0);

                }
            }
        }
    }

    return(0);

}


// ************************************************************************* //
