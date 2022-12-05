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



    dictionary combustionDict(engineControlDict.subDict("combustionSimulations"));

    scalar combustionStartTime = readScalar(combustionDict.lookup("combustionStartTime"));

    Info << "Combustion simulation starts at : " << combustionStartTime << endl;

    scalar combustionEndTime =  readScalar(combustionDict.lookup("combustionEndTime"));

    Info << "Combustion simulation ends at : " << combustionEndTime << endl;

    word initCaseName(combustionDict.lookup("initCaseName"));

    Info << "Templates found in : " << initCaseName << endl;

    dictionary constantDict(combustionDict.subDict("constant"));

    dictionary systemDict(combustionDict.subDict("system"));

    wordList filesToCopyConstant(constantDict.lookup("filesToCopy"));

    Info << "The following dictionaries will be copied in constant : " << nl << filesToCopyConstant << endl;

    wordList filesToCopySystem(systemDict.lookup("filesToCopy"));

    Info << "The following dictionaries will be copied in system : " << nl << filesToCopySystem << endl;

    word fuelName(combustionDict.lookup("fuelName"));

    Info << "Fuel is : " << fuelName << endl;

    wordList otherSpecies(combustionDict.lookup("otherSpecies"));

    wordList combustionFields(combustionDict.lookup("combustionFields"));

    Switch resetZ(combustionDict.lookup("resetZ"));

    wordList utilitiesToRun(0);

    if(combustionDict.found("utilitiesToRun"))
    {
        utilitiesToRun = wordList(combustionDict.lookup("utilitiesToRun"));
    }

    Switch decomposeFirstCase(combustionDict.lookup("decomposeFirstCase"));

    Info << "The following combustion files will be copied in start time directory of every case : " << nl << filesToCopySystem << endl;

    label irci = -1;
    label lcci = -1;
    label erci = -1;

    for(label iCycle = 0; iCycle < engineCycles.nCycles(); iCycle++)
    {
        for(label iMesh = 0; iMesh < engineCycles.nMeshes(); iMesh++)
        {

            scalar caseStartTime =
                engineCycles.startTimes()[iMesh] + iCycle*720;
            
            Info << "caseStartTime = " << caseStartTime 
                << ", combustionStartTime = " << combustionStartTime
                << ", combustionEndTime = " << combustionEndTime
                << ", dComb start = " << mag(caseStartTime-combustionStartTime)
                << ", dComb end = " << mag(caseStartTime-combustionEndTime)
                << endl;                

            if(mag(combustionStartTime-caseStartTime) < SMALL)
            {
                irci = iMesh;
            }
            if(mag(combustionEndTime-caseStartTime) < SMALL)
            {
                erci = iMesh;
            }
            lcci = irci - 1;
        }
    }

    if(irci == -1 || erci == -1 || lcci == -1)
    {   
        Info << "irci = " << irci << endl;
        Info << "erci = " << irci << endl;
        Info << "lcci = " << irci << endl;
        FatalErrorIn("Cannot find combustionStartTime or combustionEndTime") << abort(FatalError);
        //FatalErrorIn("The sum of number of flamelets per injector does not match the total number of flamelets") << abort(FatalError);
    }

    Info << "start case: " << engineCycles.startTimes()[irci] << endl;
    Info << "end case: " << engineCycles.startTimes()[erci] << endl;
    Info << "to map case: " << engineCycles.startTimes()[lcci] << endl;

    word caseMapSource, caseMapTarget;

    Info << "Copying dictionaries into constant directory" << endl;

    for(label iCycle = 0; iCycle < engineCycles.nCycles(); iCycle++)
    {
        for(label iMesh = 0; iMesh < engineCycles.nMeshes(); iMesh++)
        {

            scalar caseStartTime =
                engineCycles.startTimes()[iMesh] + iCycle*720;

            if(caseStartTime >=  engineCycles.startTimes()[irci] && caseStartTime <= engineCycles.startTimes()[erci])
            {

                // copy dicts/files to constant
                forAll(filesToCopyConstant, filei)
                {

                    string cmd = "cp " + initCaseName + "/constant/" + filesToCopyConstant[filei] + " case";

                    word angle = Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );
                    #include "getCaseName.H"
                    cmd += "/constant";

                    Info << "cmd = " << cmd << endl;
                    runCommand(cmd, test);
                }

                // copy dicts/files to system
                forAll(filesToCopySystem, filei)
                {

                    string cmd = "cp  " + initCaseName + "/system/" + filesToCopySystem[filei] + " case";

                    word angle = Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );
                    #include "getCaseName.H"
                    cmd += "/system";

                    Info << "cmd = " << cmd << endl;
                    runCommand(cmd, test);

                }

                // reset the case directory
                {
                    string cmd = "rm case";
                    word angle = Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );
                    #include "getCaseName.H"
                    cmd += "/";
                    cmd += angle;
                    cmd += "/*";

                    cmd = "cp init/0/* ";
                    cmd += "case"+angle + "/";
                    cmd += Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );

                    Info << "cmd = " << cmd << endl;
                    runCommand(cmd, test);

                }

                // copy the combustion fields

                {
                    forAll(combustionFields, fieldi)
                    {
                        string cmd = "cp " + initCaseName + "/0/" + combustionFields[fieldi] + " case";
                        word angle = Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );
                        #include "getCaseName.H"
                        cmd += "/" + Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );

                        Info << "cmd = " << cmd << endl;
                        runCommand(cmd, test);

                    }

                }

                // copy the species fields

                {
                    forAll(otherSpecies, speci)
                    {
                        string cmd = "cp " + initCaseName + "/0/" + otherSpecies[speci] + " case";
                        word angle = Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );
                        #include "getCaseName.H"
                        cmd += "/" + Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );

                        Info << "cmd = " << cmd << endl;
                        runCommand(cmd, test);

                        cmd = "cp " + initCaseName + "/0/" + otherSpecies[speci] + " case";
                        angle = Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );
                        #include "getCaseName.H"
                        cmd += "/" + Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );
                        //cmd += "/Yt" +  otherSpecies[speci];
                        cmd += "/" + otherSpecies[speci] + "unburnt";
                        Info << "cmd = " << cmd << endl;
                        runCommand(cmd, test);

                    }

                }

                // copy the fuel fields
                {
                    string cmd = "cp " + initCaseName + "/0/" + fuelName + " case";
                    word angle = Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );
                    #include "getCaseName.H"
                    cmd += "/" + Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );

                    Info << "cmd = " << cmd << endl;
                    runCommand(cmd, test);
                    cmd = "cp " + initCaseName + "/0/" + fuelName + " case";
                    angle = Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );
                    #include "getCaseName.H"
                    cmd += "/" + Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );
                    //cmd += "/Yt" +  fuelName;
                    cmd += "/" + fuelName + "unburnt";

                    Info << "cmd = " << cmd << endl;
                    runCommand(cmd, test);
                }

                {

                    if(combustionStartTime ==  engineCycles.startTimes()[iMesh] )
                    {

                        caseMapTarget = "case";

                        word targetAngle = Foam::name(caseStartTime);

                        if(caseStartTime<10)
                        {
                            targetAngle="000"+targetAngle;
                        }
                        else if(caseStartTime<100)
                        {
                            targetAngle="00"+targetAngle;
                        }
                        else if(caseStartTime<1000)
                        {
                            targetAngle="0"+targetAngle;
                        }

                        caseMapTarget += targetAngle;


                        caseMapSource = "case";

                        word sourceAngle =  Foam::name(engineCycles.startTimes()[irci-1]);

                        if(caseStartTime<10)
                        {
                            sourceAngle="000"+sourceAngle;
                        }
                        else if(caseStartTime<100)
                        {
                            sourceAngle="00"+sourceAngle;
                        }
                        else if(caseStartTime<1000)
                        {
                            sourceAngle="0"+sourceAngle;
                        }

                        caseMapSource += sourceAngle;



                    }

                }

            }

        }

    }

    Info << "source = " << caseMapSource << ", target = " << caseMapTarget << endl;

    string cmd = "engineMapFields " + caseMapSource + " -case " + caseMapTarget + " -sourceTime " + Foam::name(combustionStartTime) ;

    Info << "cmd = " << cmd << endl;
    runCommand(cmd, test);

    cmd = "cp " + caseMapTarget + "/" + Foam::name(combustionStartTime) + "/T " + caseMapTarget + "/" + Foam::name(combustionStartTime) + "/Tu";
    Info << "cmd = " << cmd << endl;
    runCommand(cmd, test);

    if(resetZ)
    {
        cmd = "cp " + initCaseName + "/0/Z " + caseMapTarget + "/" + Foam::name(combustionStartTime) + "/";
        runCommand(cmd, test);

        cmd = "cp  " + initCaseName + "/0/Z2 " + caseMapTarget + "/" + Foam::name(combustionStartTime) + "/";
        runCommand(cmd, test);
    }

    forAll(utilitiesToRun, uti)
    {
        string cmd = utilitiesToRun[uti];

        cmd += " -case " + caseMapTarget;
        runCommand(cmd, test);
    }

    {
        forAll(otherSpecies, speci)
        {

            string cmd = "cp " + caseMapTarget + "/" + Foam::name(combustionStartTime) + "/" + otherSpecies[speci] + " " + caseMapTarget + "/" + Foam::name(combustionStartTime) + "/" + otherSpecies[speci] + "unburnt";
            runCommand(cmd, test);

        }

        // copy the fuel fields
        {

            string cmd = "cp " + caseMapTarget + "/" + Foam::name(combustionStartTime) + "/" + fuelName + " " + caseMapTarget + "/" + Foam::name(combustionStartTime) + "/" + fuelName + "unburnt";
            runCommand(cmd, test);

        }

    }


    // decompose the case
    if(decomposeFirstCase)
    {
        cmd = "decomposePar -case " + caseMapTarget + " -force";
        runCommand(cmd, test);
    }


    return(0);

}


// ************************************************************************* //
