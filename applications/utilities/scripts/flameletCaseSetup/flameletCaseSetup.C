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

    label nSubDomains = readLabel(flameletControlDict.lookup("numberOfSubDomains"));
    Switch parallelRun(flameletControlDict.lookup("parallelRun"));
    Switch parallelSource(flameletControlDict.lookup("parallelSource"));
    scalar sourceTime(readScalar(flameletControlDict.lookup("sourceTime")));
    Switch multiComponentFuel(false);
    Switch tabulatedKinetics(false);

    label nFlamelets = readLabel(flameletControlDict.lookup("nFlamelets"));

    if(flameletControlDict.found("multiComponentFuel"))
    {
        multiComponentFuel =  Switch(flameletControlDict.lookup("multiComponentFuel"));
    }
    if(flameletControlDict.found("tabulatedKinetics"))
    {
        tabulatedKinetics =  Switch(flameletControlDict.lookup("tabulatedKinetics"));
    }

    Switch dualGasFuel(flameletControlDict.lookupOrDefault(("dualGasFuel"),false)); 
    label nGasFlamelets = 0;    

    if(dualGasFuel)
    {
        nGasFlamelets = readLabel(flameletControlDict.lookup("nGasFlamelets")); 
    }


    {

        string cmd1 = "createFlameletCase -case " + args.path();
        
        label iRun1 = runCommand(cmd1, test);

        if(iRun1 != 0)
        {
            Info << "Error running\n" << cmd1 << "\nAborted" << endl;
            return 1;
        }

        string cmd2 = "createFlameletFields -case " + args.path();

        if(dualGasFuel)
        {
            cmd2 += " -dualFuel";  
        }
        

        label iRun2 = runCommand(cmd2, test);

        if(iRun2 != 0)
        {
            Info << "Error running\n" << cmd2 << "\nAborted" << endl;
            return 1;
        }

        // clean meshPhi

        string cmd00 = "rm -rf " + args.path() + "/processor*/" + Foam::name(sourceTime) + "/meshPhi";
        label iRun00 = runCommand(cmd00, test);

        string cmd0 = "rm -rf " + args.path() + "/" + Foam::name(sourceTime) + "/meshPhi";
        label iRun0 = runCommand(cmd0, test);


        if(parallelSource)
        {
            string cmd1 = "mpirun -np " + Foam::name(nSubDomains) + " createFlameletFields -case " + args.path() + " -parallel";

            if(dualGasFuel)
            {
                cmd1 += " -dualFuel";  
            }

            label iRun1 = runCommand(cmd1, test);

            if(iRun1 != 0)
            {
                Info << "Error running\n" << cmd1 << "\nAborted" << endl;
                return 1;
            }

        }

        if(!multiComponentFuel)
        {

            if(tabulatedKinetics)
            {

                if(!parallelRun)
                {
                    string cmdTab = "setTabulatedFlameletFields -case " + args.path();
                    label iRunTab = runCommand(cmdTab, test);

                    if(iRunTab != 0)
                    {
                        Info << "Error running\n" << cmdTab << "\nAborted" << endl;
                        return 1;
                    }
                }
                else
                {
                    string cmdTabPar = "mpirun -np " + Foam::name(nSubDomains) + " setTabulatedFlameletFields -case " + args.path() + " -parallel";
                    label iRunTabPar = runCommand(cmdTabPar, test);

                    if(iRunTabPar != 0)
                    {
                        Info << "Error running\n" << cmdTabPar << "\nAborted" << endl;
                        return 1;
                    }
                }

            }

            for(label nf = 0; nf < nFlamelets; nf++)
            {
                string cmd4 = "setFlameletFieldsRegion -case " + args.path() + " -singleFlamelet " + Foam::name(nf);
                label iRun4 = runCommand(cmd4, test);

                if(iRun4 != 0)
                {
                    Info << "Error running\n" << cmd4 << "\nAborted" << endl;
                    return 1;
                }
            }

            for(label nf = nFlamelets; nf < nGasFlamelets; nf++)
            {
                string cmd4 = "setFlameletFieldsRegionDualFuel -case " + args.path() + " -singleFlamelet " + Foam::name(nf) + " -dualFuel";
                label iRun4 = runCommand(cmd4, test);

                if(iRun4 != 0)
                {
                    Info << "Error running\n" << cmd4 << "\nAborted" << endl;
                    return 1;
                }
            }

        }
        else
        {

            if(tabulatedKinetics)
            {

                if(!parallelRun)
                {
                    string cmdTab = "setTabulatedFlameletFields -case " + args.path();
                    label iRunTab = runCommand(cmdTab, test);

                    if(iRunTab != 0)
                    {
                        Info << "Error running\n" << cmdTab << "\nAborted" << endl;
                        return 1;
                    }
                }
                else
                {
                    string cmdTabPar = "mpirun -np " + Foam::name(nSubDomains) + " setTabulatedFlameletFields -case " + args.path() + " -parallel";
                    label iRunTabPar = runCommand(cmdTabPar, test);

                    if(iRunTabPar != 0)
                    {
                        Info << "Error running\n" << cmdTabPar << "\nAborted" << endl;
                        return 1;
                    }
                }

            }

            for(label nf = 0; nf < nFlamelets; nf++)
            {
                //string cmd4 = "setFlameletFieldsRegionMultiFuel -case " + args.path() + " -singleFlamelet " + Foam::name(nf);
                string cmd4 = "setFlameletFieldsRegionMultiFuel -case " + args.path() ;
                label iRun4 = runCommand(cmd4, test);

                if(iRun4 != 0)
                {
                    Info << "Error running\n" << cmd4 << "\nAborted" << endl;
                    return 1;
                }
            }
            
        }



        if(parallelRun)
        {
            string cmd5 = "decomposeFlamelets -case " + args.path() + " -nCores " + Foam::name(nSubDomains);

            if(dualGasFuel)
            {
                cmd5 += " -dualFuel" ;
            }            
            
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
