/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2018-2020 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of LibICE.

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
    setupEngineCHT

Description
    This utility sets up a multi-region case mapping informations from full cycle case.

    The utility reads system/setupEngineCHTDict to map wall heat transfer fields on defined regions. The
    setupEngineCHTDict file contains mesh region names with an

\*---------------------------------------------------------------------------*/
#include "fvCFD.H"
#include "multiCycleEngineTime.H"
#include "argList.H"
#include "IFstream.H"
#include "OFstream.H"
#include "argList.H"
#include "timeSelector.H"
#include "Time.H"
#include "engineTime.H"
#include "engineTopoChangerMesh.H"
#include <algorithm>
#include <thread>
#include <functional>
#include <vector>
#include <iostream>
#include <dirent.h>
#include <unistd.h>
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
label runCommand
(
  const string& cmd, 
  const bool& test
)
{
  if(test)
  {
      Info << "Running " << cmd << endl << endl;
      return 0;
  }
  else
  {
      Info << "Running " << cmd << endl;
      label kk = system(cmd);
      return kk;
  }
}

scalarList scalarListFromCaseFile(word fileName)
{
  std::string line;
  ifstream inputFile(fileName);
  ifstream inputFile1(fileName);
  auto count = std::count_if(std::istreambuf_iterator<char>{inputFile}, {}, [](char c) { return c == '\n'; });
  scalarList timeList(count,0);
  label kk = 0;
  while (getline(inputFile1, line)) 
  {
    scalar CAD = std::stof(line.erase(0,5));
    timeList[kk] = CAD;
    kk +=1;
  }
  inputFile.close();
  inputFile1.close();
  return timeList;
}


int main(int argc, char *argv[])
{
  #include "runCHTCase.H"
  // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
  string cyclePath;
  for( int ii = startTime; ii <= endTime; ii ++)
  {
    cyclePath = casePath + "cycle0" + Foam::name(ii);

    // Cases clone from cycle_n to cycle_n+1
    if( ii != startTime)
    {

      // make cycle_n+1 directory
      string makeCycle = "mkdir " + cyclePath;
      string cycleOldPath = casePath + "cycle0" + Foam::name(ii - 1);
      label run0 = runCommand(makeCycle, test);
      if (run0 != 0)
      {
        return 1;
      }

      forAll(simulationList,simulation)
      {
        string caseOld = cycleOldPath + "/" + simulationList[simulation];
        string caseNew = cyclePath + "/" + simulationList[simulation];

        //clone coldFlow case
        if(simulation == 0)
        {
          string oldColdFlow = "cycle0" + Foam::name(ii - 1) + "/" + simulationList[simulation];
          string newColdFlow = "cycle0" + Foam::name(ii) + "/" + simulationList[simulation];

          string copy = "cloneFullCycleCase -sourceCase " + oldColdFlow + " -targetCase "  + newColdFlow;
          label run0 = runCommand(copy, test);
          if (run0 != 0)
          {
            return 1;
          }

          if(ii == 1)
          {

            string cpNewTBC = "cp " + casePath + "/system/coldFlow/init/0/T " + caseNew + "/init/0/";

            label run1 = runCommand(cpNewTBC, test);
            if (run1 != 0)
            {
              return 1;
            }

          }

          // Change to the subdirectory
          if (!test)
          {
            if (chdir(caseNew.c_str()) != 0) {
                std::cerr << "Failed to change directory to '" << caseNew << "': "
                          << strerror(errno) << "\n";
                return 1;
            }
          }
          else
          {
            Info << "Change directory to " << caseNew << endl << endl;
          }

          //CopyInitCond script
          string CopyInitCond = "./CopyInitCond.sh";
          label run3 = runCommand(CopyInitCond, test);
          if (run3 != 0)
          {
            return 1;
          }

          // Change to the subdirectory
          if (!test)
          {
            if (chdir(casePath.c_str()) != 0) {
                std::cerr << "Failed to change directory to '" << caseNew << "': "
                          << strerror(errno) << "\n";
                return 1;
            }
          }
          else
          {
            Info << "Change directory to " << casePath << endl << endl;
          }

        }

        // clone combustion case
        if(simulation == 1)
        {
          string copy = "foamCloneCase  -add /" + Foam::name(combustionStartTime) + " " + caseOld + " "  + caseNew ;
          label run0 = runCommand(copy, test);
          if (run0 != 0)
          {
            return 1;
          }



          string cpNewTBC = "cp " + casePath + "/system/combustion/init/T " + caseNew + "/" + Foam::name(combustionStartTime);
          
          label run1 = runCommand(cpNewTBC, test);
          if (run1 != 0)
          {
            return 1;
          }

          

        }


        //clone cht case 
        if(simulation == 2)
        {
          string copy = "foamCloneCase " + caseOld + " "  + caseNew ;
          label run0 = runCommand(copy, test);
          if (run0 != 0)
          {
            return 1;
          }

          //map CHT walls temperatures to cycle_n+1 coldFlow case and create and copy linerTemperatureData
          string map = "mapCHTToFlow -case "+ caseOld + " -cycleNumber " + Foam::name(ii - 1);
          label run4 = runCommand(map, test);
          if (run4 != 0)
          {
            return 1;
          }
        }
      }

    }
    Info << "Cycle" << ii << endl;
    string decompose;
    string run;
    string caseII;
    string reconstruct;

    //run coldFlow, combustion and cht (if to manage possibility to restart not from the coldFlow)
    forAll(simulationList,simulation)
    {      
      
      caseII = cyclePath + "/" + simulationList[simulation];
      if(simulation == 0 && (ii > startTime || startCase == "coldFlow"))
      {
        // Change to the subdirectory toc oldFlow directory
        if (!test)
        {
          if (chdir(caseII.c_str()) != 0) {
              std::cerr << "Failed to change directory to '" << caseII << "': "
                        << strerror(errno) << "\n";
              return 1;
          }
        }
        else
        {
          Info << "Change directory to " << caseII << endl << endl;
        }

        // run coldFlow
        run = solverList[simulation];
        label run0 = runCommand(run, test);
        if (run0 != 0)
        {
          return 1;
        }

        // create fullCycleCase in coldFlow
        string createFullCycleCase = "createFullCycleCase -soft";
        label run1 = runCommand(createFullCycleCase, test);
        if (run1 != 0)
        {
          return 1;
        }

        // // create fullCycleCase in coldFlow
        // string cpInclude = "cp -r constant/include fullCycleCase/constant";
        // run1 = runCommand(cpInclude, test);
        // if (run1 != 0)
        // {
        //   return 1;
        // }

        // Change to the general subdirectory
        if (!test)
        {
          if (chdir(casePath.c_str()) != 0) {
              std::cerr << "Failed to change directory to '" << caseII << "': "
                        << strerror(errno) << "\n";
              return 1;
          }
        }
        else
        {
          Info << "Change directory to " << casePath << endl;
        }

        // Copy of dataTime to avoid mapping errors (necessary when included with $FOAM_CASE)
        string copyDataTime = "cp -r "  + caseII + "/dataTime " + caseII + "/../";
        label cpDT = runCommand(copyDataTime, test);
        if (cpDT != 0)
        {
          return 1;
        }

        string copyCombustionMapfield = "cp " + casePath + "/system/combustionMapFieldsDicts/mapFieldsDict.coldFlowToCombustion " + cyclePath + "/" + simulationList[simulation + 1] + "/system/mapFieldsDict";
        label runCp = runCommand(copyCombustionMapfield, test);
        if (runCp != 0)
        {
          return 1;
        }

        // Map coldFlow final fields to combustion simulation
        string mapColdFlowToCombustion = "engineMapFields " + caseII + "/" + caseCFToCombustion + " -case " + cyclePath + "/" + simulationList[simulation + 1] + " -sourceTime latestTime -mapMethod interpolate";
        label run2 = runCommand(mapColdFlowToCombustion, test);
        if (run2 != 0)
        {
          return 1;
        }

      }

      if(simulation == 1 && (ii > startTime ||(startCase == "combustion" || startCase == "coldFlow")))
      {

        // run setTabulatedFlameletFields
        string setTabFF = "setTabulatedFlameletFields -case " + caseII;
        label run0 = runCommand(setTabFF, test);
        if (run0 != 0)
        {
          return 1;
        }

        // decompose combustion case
        decompose = "decomposePar -case " + caseII + " -force";
        label run1 = runCommand(decompose, test);
        if (run1 != 0)
        {
          return 1;
        }

        // run combustion case
        run = "mpirun -np " + Foam::name(nCoresList[simulation]) + " " + solverList[simulation] + " -parallel -case " + caseII;
        label run2 = runCommand(run, test);
        if (run2 != 0)
        {
          return 1;
        }

        // Change to the subdirectory to combustion case
        if (!test)
        {
          if (chdir(caseII.c_str()) != 0) {
              std::cerr << "Failed to change directory to '" << caseII << "': "
                        << strerror(errno) << "\n";
              return 1;
          }
        }
        else
        {
          Info << "Change directory to " << caseII << endl << endl;
        }

        // reconstructParallel
        reconstruct = "reconstructParallel -nProc "+ Foam::name(nCoresReconstruction);
        label run4 = runCommand(reconstruct, test);
        if (run4 != 0)
        {
          return 1;
        }

        // Change back to general directory
        if (!test)
        {
          if (chdir(casePath.c_str()) != 0) {
              std::cerr << "Failed to change directory to '" << caseII << "': "
                        << strerror(errno) << "\n";
              return 1;
          }
        }
        else
        {
          Info << "Change directory to " << casePath << endl << endl;
        }

        //rm combustion processor*
        reconstruct = "rm -r "+ caseII + "/processor*";
        label run5 = runCommand(reconstruct, test);
        if (run5 != 0)
        {
          return 1;
        }

        //setup cht case
        string setupCHT = "setupEngineCHT -case " + cyclePath + "/" + simulationList[simulation + 1] + " -cycleNumber " + Foam::name(ii) + " -runAll";
        label run6 = runCommand(setupCHT, test);
        if (run6 != 0)
        {
          return 1;
        }

        //setup cht piston
        string setupCHTPiston = "setupEngineCHT -case " + cyclePath + "/" + simulationList[simulation + 1] + " -cycleNumber " + Foam::name(ii) + " -piston -runAll";
        label run7 = runCommand(setupCHTPiston, test);
        if (run7 != 0)
        {
          return 1;
        }

        //rm dataTime since no more necessary
        string rmDataTime = "rm -r " + caseII + "/../dataTime";
        label rmDT = runCommand(rmDataTime, test);
        if (rmDT != 0)
        {
          return 1;
        }
      }

      if(simulation == 2)
      {

        // decompose cht case
        decompose = "decomposePar -allRegions -case " + caseII + " -force";
        label run0 = runCommand(decompose, test);
        if (run0 != 0)
        {
          return 1;
        }

        //run cht case
        run = "mpirun -np " + Foam::name(nCoresList[simulation]) + " " + solverList[simulation] + " -parallel -case " + caseII;
        label run1 = runCommand(run, test);
        if (run1 != 0)
        {
          return 1;
        }

        //reconstruct cht case
        reconstruct = "reconstructPar -allRegions -case "+ caseII + " -latestTime";
        label run2 = runCommand(reconstruct, test);
        if (run2 != 0)
        {
          return 1;
        }

        //rm cht processor*
        reconstruct = "rm -r "+ caseII + "/processor*";
        label run3 = runCommand(reconstruct, test);
        if (run3 != 0)
        {
          return 1;
        }

      }
    }

  }
  return 0;
}