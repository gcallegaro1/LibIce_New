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


    argList::addBoolOption
    (
        "dualFuel",
        "initialize dualFuel data"
    );

    argList::validOptions.insert("nCores", "number of cores for decomposition");
    
#   include "setRootCase.H"

    const bool test = args.optionFound("test");


    IFstream controlFile(args.path()/"flameletSetup");
    dictionary flameletControlDict(controlFile);

    label nFlamelets = readLabel(flameletControlDict.lookup("nFlamelets"));
    labelList nFlameletsPerInjector(flameletControlDict.lookup("nFlameletsPerInjector"));
    scalar sourceTime = readScalar(flameletControlDict.lookup("sourceTime"));

    Switch parallelRun(flameletControlDict.lookup("parallelRun"));

    Switch decomposeGeometry(flameletControlDict.lookup("decomposeGeometry"));

    if(sum(nFlameletsPerInjector) != nFlamelets)
    {
        FatalErrorIn("Total number of flamelets") << nFlamelets
        << " is not equal to the sum of the number of flamelets per injector"
        << sum(nFlameletsPerInjector) << abort(FatalError);

    }

    const bool dualFuel  = args.optionFound("dualFuel");

    label nGasFlamelets = 0;
    if(dualFuel)
    {
        nGasFlamelets = readLabel(flameletControlDict.lookup("nGasFlamelets"));    
    }    
    
    if(parallelRun)
    {
    
        if(decomposeGeometry)
        {
            string cmd1 = "decomposePar -case " + args.path() + " -force";
            label iRun1 = runCommand(cmd1, test);
            if(iRun1 != 0)
            {
                Info << "Error running\n" << cmd1 << "\nAborted" << endl;
                return 1;
            }
        }


        // clean meshPhi
        {
            string cmd1 = "rm -rf " + args.path() + "/processor*/" + Foam::name(sourceTime) + "/meshPhi";
            label iRun1 = runCommand(cmd1, test);

            string cmd2 = "rm -rf " + args.path() + "/" + Foam::name(sourceTime) + "/meshPhi";
            label iRun2 = runCommand(cmd2, test);

        }


        // clean all past decomposed regions
        {
            string cmd1 = "rm -rf " + args.path() + "/processor*/" + Foam::name(sourceTime) + "/flameletRegion*";
            label iRun1 = runCommand(cmd1, test);

            string cmd2 = "rm -rf " + args.path() + "/processor*/constant/flameletRegion*";
            label iRun2 = runCommand(cmd2, test);
        }

        for(label kk = 0; kk < nFlamelets+nGasFlamelets; kk++)
        {

            
            string cmd1 = "decomposePar -case " + args.path() + " -region flameletRegion" + Foam::name(kk);

            if(args.options().found("nCores"))
            {
                label nCores = readLabel(IStringStream(args.options()["nCores"])());


                string removeSubDomains = 
                                            "sed -i '/numberOfSubdomains/c \\numberOfSubdomains " 
                                            + Foam::name(nCores) 
                                            + ";' " 
                                            + args.path() 
                                            + "/system/flameletRegion" 
                                            + Foam::name(kk) 
                                            + "/decomposeParDict";

                label removeLine = runCommand(removeSubDomains, test);

                if(removeLine != 0)
                {
                    Info << "Error running\n" << removeLine << "\nAborted" << endl;
                    return 1;
                }

            }            

            label iRun1 = runCommand(cmd1, test);

            if(iRun1 != 0)
            {
                Info << "Error running\n" << cmd1 << "\nAborted" << endl;
                return 1;
            }

        }
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
