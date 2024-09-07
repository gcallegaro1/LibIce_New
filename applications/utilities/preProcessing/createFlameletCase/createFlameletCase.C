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
    moveDynamicMesh

Description
    Mesh motion and topological mesh changes utility.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"

#include "argList.H"
#include "OFstream.H"
#include "IFstream.H"
#include "timeSelector.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
// Main program:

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


int main(int argc, char *argv[])
{

    timeSelector::addOptions();

    argList::addBoolOption
    (
        "test",
        "displays only the commands but does not run them"
    );

#   include "setRootCase.H"
    const bool test = args.optionFound("test");
    IFstream controlFile(args.path()/"flameletSetup");
    dictionary flameletControlDict(controlFile);

    word caseToClone(flameletControlDict.lookup("caseToClone"));
    Switch parallelRun(flameletControlDict.lookup("parallelRun"));
    Switch parallelSource(flameletControlDict.lookup("parallelSource"));
    
    scalar sourceTime(readScalar(flameletControlDict.lookup("sourceTime")));

    Switch useReconstructParMesh(flameletControlDict.lookupOrDefault(("useReconstructParMesh"),false)); 

    word templateCaseName(flameletControlDict.lookup("flameletCase"));

    labelList nFlameletsPerInjector(flameletControlDict.lookup("nFlameletsPerInjector"));

    Switch dualGasFuel(flameletControlDict.lookupOrDefault(("dualGasFuel"),false)); 
    label nGasFlamelets = 0;    

    if(dualGasFuel)
    {
        nGasFlamelets = readLabel(flameletControlDict.lookup("nGasFlamelets")); 
    }
    


    // copy constant and system from caseToClone
    {
        Info << "copying constant and system directories from " << caseToClone << endl;

        string cmd1 = "cp -r " + caseToClone + "/constant " + args.path();
        label iRun1 = runCommand(cmd1, test);

        if(iRun1 != 0)
        {
            Info << "Error running\n" << cmd1 << "\nAborted" << endl;
            return 1;
        }

        
        string cmd3 = "rm -rf " + args.path() + "/constant/flameletRegion*";
        system(cmd3);

        string cmd2 = "cp -r " + caseToClone + "/system " + args.path();
        label iRun2 = runCommand(cmd2, test);

        if(iRun2 != 0)
        {
            Info << "Error running\n" << cmd2 << "\nAborted" << endl;
            return 1;
        }

        string cmd4 = "rm -rf " + args.path() + "/system/flameletRegion*";
        system(cmd4);


    }

    // copy start time directory
    if(!parallelRun)
    {
        string cmd1 = "cp -r " + caseToClone + "/" + Foam::name(sourceTime) + " " + args.path()  ;
        label iRun1 = runCommand(cmd1, test);
        if(iRun1 != 0)
        {
            Info << "Error running\n" << cmd1 << "\nAborted" << endl;
            return 1;
        }

        string cmd4 = "rm -rf " + args.path()  +  "/" + Foam::name(sourceTime) + "/flameletRegion*";
        system(cmd4);
        
    }
    else
    {

        if(parallelSource)
        {
            string cmd2 = "tar cfz " + caseToClone + "/setup.tgz " + caseToClone + "/processor*/" + Foam::name(sourceTime) ;
            label iRun2 = runCommand(cmd2, test);

            if(iRun2 != 0)
            {
                Info << "Error running\n" << cmd2 << "\nAborted" << endl;
                return 1;
            }
        }
        else
        {
            string cmd2 = "tar cfz " + caseToClone + "/setup.tgz " + caseToClone + "/" + Foam::name(sourceTime) ;
            label iRun2 = runCommand(cmd2, test);

            if(iRun2 != 0)
            {
                Info << "Error running\n" << cmd2 << "\nAborted" << endl;
                return 1;
            }
        }
        
        string cmd3 = "cp " + caseToClone + "/setup.tgz " + args.path();
        label iRun3 = runCommand(cmd3, test);

        if(iRun3 != 0)
        {
            Info << "Error running\n" << cmd3 << "\nAborted" << endl;
            return 1;
        }

        string cmd5 = "tar xfz " + args.path() + "/setup.tgz " +   " --strip-components=1 -C " + args.path();
        label iRun5 = runCommand(cmd5, test);

        if(iRun5 != 0)
        {
            Info << "Error running\n" << cmd5 << "\nAborted" << endl;
            return 1;
        }

        string cmd4 = "rm -rf " + args.path()  +  "/processor*" + Foam::name(sourceTime) + "/flameletRegion*";

    }

    // change startTime in controlDict
    {
        string cmd1 = "sed -i '/startTime /d' " + args.path() + "/system/controlDict";

        label iRun1 = runCommand(cmd1, test);
        if(iRun1 != 0)
        {
            Info << "Error running\n" << cmd1 << "\nAborted" << endl;
            return 1;
        }

        string cmd2 = "sed -i '/startFrom/ a startTime " + Foam::name(sourceTime) + "; ' " + args.path() + "/system/controlDict";

        label iRun2 = runCommand(cmd2, test);
        if(iRun2 != 0)
        {
            Info << "Error running\n" << cmd2 << "\nAborted" << endl;
            return 1;
        }

    }

    // reconstructing the mesh
    if(parallelSource)
    {
        
        if(!useReconstructParMesh)
        {
            string cmd = "reconstructTopoMesh -case " + args.path() + " -time " + Foam::name(sourceTime);
            label iRun = runCommand(cmd, test);

            if(iRun != 0)
            {
                Info << "Error running\n" << cmd << "\nAborted" << endl;
                return 1;
            }
        }
        else
        {
            string cmd = "reconstructParMesh -case " + args.path() + " -time " + Foam::name(sourceTime);
            label iRun = runCommand(cmd, test);

            if(iRun != 0)
            {
                Info << "Error running\n" << cmd << "\nAborted" << endl;
                return 1;
            }

            string cmd2 = "reconstructPar -case " + args.path() + " -time " + Foam::name(sourceTime);
            label iRun2 = runCommand(cmd2, test);

            if(iRun2 != 0)
            {
                Info << "Error running\n" << cmd2 << "\nAborted" << endl;
                return 1;
            }

        }
    }

    // setting proper dictionaries
    {

        string cmd2 = "cp " + templateCaseName + "/constant/chemistryProperties" + " " + args.path() + "/constant/" ;
        label iRun2 = runCommand(cmd2, test);
        if(iRun2 != 0)
        {
            Info << "Error running\n" << cmd2 << "\nAborted" << endl;
            return 1;
        }

        string cmd3 = "cp " + templateCaseName + "/constant/thermophysicalProperties" + " " + args.path() + "/constant/" ;
        label iRun3 = runCommand(cmd3, test);
        if(iRun3 != 0)
        {
            Info << "Error running\n" << cmd3 << "\nAborted" << endl;
            return 1;
        }

        string cmd4 = "cp " + templateCaseName + "/constant/combustionProperties" + " " + args.path() + "/constant/" ;
        label iRun4 = runCommand(cmd4, test);
        if(iRun4 != 0)
        {
            Info << "Error running\n" << cmd4 << "\nAborted" << endl;
            return 1;
        }

        string cmd5 = "cp " + templateCaseName + "/constant/chemistryTableProperties" + " " + args.path() + "/constant/" ;
        label iRun5 = runCommand(cmd5, test);
        if(iRun5 != 0)
        {
            Info << "Error running\n" << cmd4 << "\nAborted" << endl;
            return 1;
        }


        string cmd6 = "cp " + templateCaseName + "/system/fvSchemes" + " " + args.path() + "/system/" ;
        label iRun6 = runCommand(cmd6, test);
        if(iRun6 != 0)
        {
            Info << "Error running\n" << cmd6 << "\nAborted" << endl;
            return 1;
        }

        string cmd7 = "cp " + templateCaseName + "/system/fvSolution" + " " + args.path() + "/system/" ;
        label iRun7 = runCommand(cmd7, test);
        if(iRun7 != 0)
        {
            Info << "Error running\n" << cmd6 << "\nAborted" << endl;
            return 1;
        }

    }

    // copying the flamelets in the startTime directory
    {
        for(label kk = 0; kk < sum(nFlameletsPerInjector); kk++)
        {
            string cmd1 = "cp -r " + templateCaseName + "/flameletRegion0 " + args.path() + "/" + Foam::name(sourceTime) + "/flameletRegion" + Foam::name(kk);
//            string cmd1 = "cp -r " + templateCaseName + "/flameletRegion0 " + args.path() + "/" + Foam::name(sourceTime) + "/flameletRegion" + Foam::word(kk);
            label iRun1 = runCommand(cmd1, test);
            if(iRun1 != 0)
            {
                Info << "Error running\n" << cmd1 << "\nAborted" << endl;
                return 1;
            }

            string cmd2 = "cp -r " + templateCaseName + "/constant/flameletRegion0 " + args.path() + "/" + "constant" + "/flameletRegion" + Foam::name(kk);
            label iRun2 = runCommand(cmd2, test);
            if(iRun2 != 0)
            {
                Info << "Error running\n" << cmd1 << "\nAborted" << endl;
                return 1;
            }

            string cmd3 = "cp -r " + templateCaseName + "/system/flameletRegion0 " + args.path() + "/" + "system" + "/flameletRegion" + Foam::name(kk);
            label iRun3 = runCommand(cmd3, test);
            if(iRun3 != 0)
            {
                Info << "Error running\n" << cmd3 << "\nAborted" << endl;
                return 1;
            }

            string cmd4 = "cp -r " + templateCaseName + "/constant/flamelet0Properties " + args.path() + "/" + "constant"
                            + "/flamelet" + Foam::name(kk) + "Properties";
            label iRun4 = runCommand(cmd4, test);
            if(iRun4 != 0)
            {
                Info << "Error running\n" << cmd4 << "\nAborted" << endl;
                return 1;
            }

            string cmd5 = "sed -i 's/flameletRegion0/flameletRegion"+Foam::name(kk) + "/' " + args.path()+"/constant/flamelet"+Foam::name(kk)+"Properties";
            label iRun5 = runCommand(cmd5, test);
            if(iRun5 != 0)
            {
                Info << "Error running\n" << cmd5 << "\nAborted" << endl;
                return 1;
            }

        }
    }
    
    // dual fuel
    
    if(dualGasFuel)
    {

        word templateCaseName(flameletControlDict.lookup("flameletGasCase"));
    
        for(label kk = sum(nFlameletsPerInjector); kk < sum(nFlameletsPerInjector)+nGasFlamelets; kk++)
        {
                            
            string cmd1 = "cp -r " + templateCaseName + "/flameletRegion0 " + args.path() + "/" + Foam::name(sourceTime) + "/flameletRegion" + Foam::name(kk);
//            string cmd1 = "cp -r " + templateCaseName + "/flameletRegion0 " + args.path() + "/" + Foam::name(sourceTime) + "/flameletRegion" + Foam::word(kk);
            label iRun1 = runCommand(cmd1, test);
            if(iRun1 != 0)
            {
                Info << "Error running\n" << cmd1 << "\nAborted" << endl;
                return 1;
            }

            string cmd2 = "cp -r " + templateCaseName + "/constant/flameletRegion0 " + args.path() + "/" + "constant" + "/flameletRegion" + Foam::name(kk);
            label iRun2 = runCommand(cmd2, test);
            if(iRun2 != 0)
            {
                Info << "Error running\n" << cmd1 << "\nAborted" << endl;
                return 1;
            }

            string cmd3 = "cp -r " + templateCaseName + "/system/flameletRegion0 " + args.path() + "/" + "system" + "/flameletRegion" + Foam::name(kk);
            label iRun3 = runCommand(cmd3, test);
            if(iRun3 != 0)
            {
                Info << "Error running\n" << cmd3 << "\nAborted" << endl;
                return 1;
            }

            string cmd4 = "cp -r " + templateCaseName + "/constant/flamelet0Properties " + args.path() + "/" + "constant"
                            + "/flamelet" + Foam::name(kk) + "Properties";
            label iRun4 = runCommand(cmd4, test);
            if(iRun4 != 0)
            {
                Info << "Error running\n" << cmd4 << "\nAborted" << endl;
                return 1;
            }


            string cmd5 = "sed -i 's/flameletRegion0/flameletRegion"+Foam::name(kk) + "/' " + args.path()+"/constant/flamelet"+Foam::name(kk)+"Properties";
            label iRun5 = runCommand(cmd5, test);
            if(iRun5 != 0)
            {
                Info << "Error running\n" << cmd5 << "\nAborted" << endl;
                return 1;
            }

        }
    }    



    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
