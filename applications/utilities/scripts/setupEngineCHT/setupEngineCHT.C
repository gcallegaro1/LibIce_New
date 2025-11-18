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

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
static void parallel_for
(
  int nProcessor, 
  unsigned nb_elements,
  std::function<void (int start, int end)> functor,
  bool use_threads = true
)
{
    // -------
    unsigned nb_threads = nProcessor;

    unsigned batch_size = nb_elements / nb_threads;
    unsigned batch_remainder = nb_elements % nb_threads;

    std::vector< std::thread > my_threads(nb_threads);
    
    if( use_threads )
    {
        // Multithread execution
        for(unsigned i = 0; i < nb_threads; ++i)
        {
            int start = i * batch_size;
            my_threads[i] = std::thread(functor, start, start+batch_size);
        }
    }
    else
    {
        // Single thread execution (for easy debugging)
        for(unsigned i = 0; i < nb_threads; ++i){
            int start = i * batch_size;
            functor( start, start+batch_size );
        }
    }

    // Deform the elements left
    int start = nb_threads * batch_size;
    functor( start, start+batch_remainder);

    // Wait for the other thread to finish their task
    if( use_threads )
        std::for_each(my_threads.begin(), my_threads.end(), std::mem_fn(&std::thread::join));
}

label runCommand
(
  const string& cmd, 
  const bool& test
)
{
  if(test)
  {
      Info << "Running " << cmd << endl;
      return 0;
  }
  else
  {
      Info << "Running " << cmd << endl;
      label kk = system(cmd);
      return kk;
  }
}

std::vector<std::string> splitString
(
  const std::string& str,
  char delimiter
) 
{
    std::vector<std::string> tokens;
    std::istringstream stream(str); // Create a string stream
    std::string token;

    while (std::getline(stream, token, delimiter)) {
        tokens.push_back(token); // Add each split part to the vector
    }

    return tokens;
}

bool findWordInFile
(
  const std::string& fileName, 
  const std::string& word
)
{
  std::ifstream file(fileName);
  if (!file.is_open()) {
      std::cerr << "Error: Unable to open file " << fileName << std::endl;
      return false;
  }

  std::string line;
  while (std::getline(file, line)) {
      std::istringstream iss(line);
      std::string currentWord;
      while (iss >> currentWord) {
          if (currentWord == word) {
              file.close();
              return true; // Word found
          }
      }
  }

  file.close();
  return false; // Word not found
}

scalarList scalarListFromFile(word fileName)
{
  std::string line;
  ifstream inputFile(fileName);
  ifstream inputFile1(fileName);
  auto count = std::count_if(std::istreambuf_iterator<char>{inputFile}, {}, [](char c) { return c == '\n'; });
  scalarList timeList(count,0);
  label kk = 0;
  while (getline(inputFile1, line)) 
  {
    scalar CAD = std::stof(line);
    timeList[kk] = CAD;
    kk +=1;
  }
  inputFile.close();
  inputFile1.close();
  return timeList;
}

label mappingProcedure
(
  const bool test, 
  const label nProcessors,
  scalarList timeDirs, 
  const word flowCase, 
  const bool isCombustion, 
  const wordList regionNames, 
  const bool piston, 
  engineTime& runTime,
  const scalar EVC,
  const word casePath,
  const label cycleNumber
)
{
  const int nb_elements = timeDirs.size();

  wordList fieldsToCopy;
  if(cycleNumber != 0)
  {
    fieldsToCopy = {"p","T","betav"};
  }
  else
  {
    fieldsToCopy = {"p","T","betav","TOld"};    
  }

  // move p & T & betav field in dummy directory to avoid mapping
  forAll(regionNames,region)
  {
    runCommand("mkdir " + casePath + "0/" + regionNames[region] + "_bkp", test);

    forAll(fieldsToCopy,field)
    {
      label i3 = runCommand("mv " + casePath + "0/" + regionNames[region] + "/" + fieldsToCopy[field] + " " + casePath + "0/" + regionNames[region] + "_bkp/", test);
      if(i3 != 0 && fieldsToCopy[field] == "T")
      {
          Info << "Error " << i3 << "aborted" << endl;
          return 1;
      } 
    }
  }

  // change lagrangian names to avoid mapping
  forAll(timeDirs,timeI)
  {
    word timeNameOriginal = Foam::name(timeDirs[timeI]);
    string renameLagrangian  = "mv " + flowCase + "/" + timeNameOriginal + "/lagrangian " + flowCase + "/" + timeNameOriginal + "/lagrangian.bkp";
    runCommand(renameLagrangian, test);
  }

  parallel_for(nProcessors, nb_elements, [&](int start, int end)
  {
      for(int timeI = start; timeI < end; ++timeI)
      {
          scalar timeOriginal = timeDirs[timeI];

          scalar time = timeOriginal;
          if(isCombustion)
          {
              time += 360;
          }

          word timeNameOriginal = Foam::name(timeOriginal);
          word timeName = Foam::name(time);

          word whfName = "wallHeatFlux_" + timeName ;

          if(time > EVC && isCombustion )
          {
            whfName += "_COMB";
          }
          if(time > EVC && !isCombustion )
          {
            whfName += "_CF";
          }

          // Rename file name in the original flow case
          string changeName = "cp " + flowCase + "/" + timeNameOriginal + "/wallHeatFlux " 
              + flowCase + "/" + timeNameOriginal + "/" + whfName;
          runCommand(changeName, test);

          // check if ACMI is activated (implemented since it is possible that liner boundary name changes duuring mapping)
          string boundaryFile = flowCase + "/" + timeNameOriginal + "/polyMesh/boundary"; 
          bool ACMI = findWordInFile(boundaryFile,"linerACMI");

          //copy correct mapField dict
          string copyDict;
          if(ACMI)
          {
              copyDict = "cp " + casePath + "/../../system/chtMapFieldsDicts/mapFieldsDict.ACMI "+ casePath + "system/mapFieldsDict";
          }
          else
          {
              copyDict = "cp " + casePath + "/../../system/chtMapFieldsDicts/mapFieldsDict.CHT " + casePath + "system/mapFieldsDict";
          }
          runCommand(copyDict, test);

          forAll(regionNames,region)
          {
            //copy dummy wallHeatFlux boundaryfield to correct time to map
            string copy0= "cp " + casePath + "/../../system/0AusiliaryCht/wallHeatFlux.0 " + casePath + "0/" + regionNames[region] + "/" + whfName;
            runCommand(copy0, test);

            scalar pistonPosition = 0;

            if(piston)
            {
              pistonPosition = runTime.pistonPosition(timeDirs[timeI]);
              Pout << pistonPosition << endl;

              string transformPoint = "transformPoints -region piston -translate '(0 0 " + Foam::name(-pistonPosition)+")' -case " + casePath;
              runCommand(transformPoint,test);
            }

            // map from flow simulation
            string map = "mapFields " +  flowCase + " -sourceTime " + timeNameOriginal 
                + " -mapMethod mapNearest -targetRegion " + regionNames[region]
                + " > " + casePath + "log.map_" + regionNames[region] +"_" + timeName + "  -case " + casePath;
            runCommand(map, test);

            if(piston)
            {
              string transformPointReverse = "transformPoints -region piston -translate '(0 0 "  + Foam::name(pistonPosition)+")' -case " + casePath;
              runCommand(transformPointReverse,test);
            }
          }
 
          //remove previously created time wallheat flux in flow case
          string remove = "rm " + flowCase + "/" + timeNameOriginal 
                      + "/" + whfName;
          runCommand(remove, test);
      }
  });

  forAll(regionNames,region)
  {
    forAll(fieldsToCopy,field)
    {
      runCommand("mv " + casePath + "0/" + regionNames[region] + "_bkp/" + fieldsToCopy[field] + " " + casePath + "0/" +regionNames[region] + "/" , test);
    }
    runCommand("rm -r " + casePath + "0/" + regionNames[region]+ "_bkp ", test);
  }

  // change back lagrangian names
  forAll(timeDirs,timeI)
  {
    word timeNameOriginal = Foam::name(timeDirs[timeI]);
    string renameBackLagrangian  = "mv " + flowCase + "/" + timeNameOriginal + "/lagrangian.bkp " + flowCase + "/" + timeNameOriginal + "/lagrangian";
    runCommand(renameBackLagrangian, test);
  }
  return 0;
}

scalarList CADListFromWHFFile(word fileName)
{
      std::string line;
    char delimiter = '_'; 
    // Open the file
    ifstream inputFile(fileName);
    ifstream inputFile1(fileName);
    // count the lines of the file
    auto count = std::count_if(std::istreambuf_iterator<char>{inputFile}, {}, [](char c) { return c == '\n'; });
    // write a scalar list with the mapped heat fluxes
    scalarList CADList(count,0);
    label kk = 0;
    while (getline(inputFile1, line)) 
    {
        std::vector<std::string> result = splitString(line, delimiter);
        scalar CAD = std::stof(result[1]);
        CADList[kk] = CAD;
        kk +=1;
    }
    inputFile.close();
    inputFile1.close();
    sort(CADList);

    return CADList;
}

void postProcessLinerPatch
(
  word linerRegionName,
  engineTime& runTime,
  scalar pistonOffset,
  scalarList timesListInternal,
  scalar EVC,
  bool test,
  const word casePath  
)
{
  // Create dummy liner directory for safety reasons
  string mkBackup = "cp -r " + casePath + "0/" + linerRegionName + " " + " " + casePath + "0/" + linerRegionName +"_bkp";
  runCommand(mkBackup,test);

  PtrList<fvMesh> sourceMeshes{};
  sourceMeshes.append
  (
      new fvMesh
      (
          IOobject
          (
              linerRegionName, 
              runTime.timeName(), 
              runTime, 
              IOobject::MUST_READ
          )
      )
  );
  const fvMesh& currentSourceMesh = sourceMeshes[sourceMeshes.size()-1];

  forAll(timesListInternal,time)
  {
    scalar CAD = timesListInternal[time];
    scalar pistonPositionRel = runTime.pistonPosition(CAD);
    scalar pistonPosition = pistonOffset - pistonPositionRel;

    Info << "CAD: " << CAD << "\tPiston position: " << pistonPosition << endl;

    word whfName = "wallHeatFlux_" + Foam::name(CAD);

    if(CAD > EVC)
    {
      whfName += "_COMB";
    }

    //read mapped wall heat flux
    volScalarField WHF
    (
        IOobject
        (
            whfName,
            runTime.timeName(),
            currentSourceMesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        currentSourceMesh
    );

    // get liner patch ID if it exists
    label patchLiner = currentSourceMesh.boundary().findPatchID("liner"); 

    volScalarField::Boundary& WHFBoundary = WHF.boundaryFieldRef();

    // IF IS A LINER PATCH
    if (patchLiner != -1)
    {
        scalarField& WHFLiner = WHFBoundary[patchLiner];
        const polyPatch& liner = currentSourceMesh.boundaryMesh()[patchLiner];

        forAll(WHF.boundaryField()[patchLiner], facei)
        {
            // Get the global face index
            label globalFaceIndex = liner.start() + facei;

            // Set wall heat flux to zero below the piston position
            if (currentSourceMesh.Cf()[globalFaceIndex].component(2) < pistonPosition)
            {
                WHFLiner[facei] = 0;
            }
        }
    }
    WHF.write();
  }
}

void computeAverageHT
(
  wordList regionNames,
  engineTime& runTime,
  scalarList timesList,
  bool  internal,
  scalar EVC,
  const word casePath
)
{
  PtrList<fvMesh> sourceMeshes{};
  word mappedName = "mapped_";
  word cycleAveragewallHeatFlux = "cycleAveragewallHeatFlux";
  if(internal)
  {
    mappedName += "internal_";
    cycleAveragewallHeatFlux += "_internal";
  }
  else
  {
    mappedName += "external_";
    cycleAveragewallHeatFlux += "_external";
  }
  forAll(regionNames, regIndex)
      {
          word currentRegionName = regionNames[regIndex];
          fileName  outputFilePath(casePath + mappedName + "Heat_"+currentRegionName+".txt");
          fileName  outputFile1Path(casePath + mappedName + "CumulativeHeat_"+currentRegionName+".txt");
          OFstream outFile(outputFilePath);
          OFstream outFile1(outputFile1Path);
          Foam::Info << "Reading source mesh for region " << currentRegionName << Foam::endl;

          sourceMeshes.append
          (
              new fvMesh
              (
                  IOobject
                  (
                      currentRegionName, 
                      runTime.timeName(), 
                      runTime, 
                      IOobject::MUST_READ
                  )
              )
          );
          const fvMesh& currentSourceMesh = sourceMeshes[sourceMeshes.size()-1];
          const fvPatchList& patches = currentSourceMesh.boundary();

          volScalarField WEF
          (
              IOobject
              (
                  cycleAveragewallHeatFlux,
                  runTime.timeName(),
                  currentSourceMesh,
                  IOobject::NO_READ,
                  IOobject::AUTO_WRITE
              ),
              currentSourceMesh,
              dimensionedScalar("zero", dimPower/dimArea, 0.0),
              calculatedFvPatchScalarField::typeName
          );

          volScalarField::Boundary& WEFBoundary = WEF.boundaryFieldRef();
          scalarList CADOldDummyList(WEFBoundary.size(),-1.0);
          bool first = true;
          scalar t0 = 0.0;
          scalar tEnd = 0.0;

          // For all the mapped wall heat fluxes compute comulative heat exchanged
          for (label ii = 0; ii < timesList.size()-1; ii++)
          {
              scalar CAD = timesList[ii];
              scalar time = runTime.userTimeToTime(CAD);
              if(first)
              {
                  t0 = time;
              }

              tEnd = time;


              word whfName = "wallHeatFlux_" + Foam::name(CAD);

              if(CAD > EVC && internal)
              {
                whfName += "_COMB";
              }
            
              if(CAD > EVC && !internal)
              {
                whfName += "_CF";
              }

              //read mapped wall heat flux
              volScalarField WHF
              (
                  IOobject
                  (
                      whfName,
                      runTime.timeName(),
                      currentSourceMesh,
                      IOobject::MUST_READ,
                      IOobject::AUTO_WRITE
                  ),
                  currentSourceMesh
              );
              Info << "Region: " << currentRegionName << "\tTime: " << CAD << "\t" << EVC << endl;

              volScalarField::Boundary& WHFBoundary = WHF.boundaryFieldRef();
              //Compute the comulative heat transfered for all patches
              if(!first)
              {
                  outFile << CAD << "\t";
                  scalar dt = (runTime.userTimeToTime(timesList[ii + 1]) - time)/2 + (time - runTime.userTimeToTime(timesList[ii-1]))/2;
                  scalar dCAD = (timesList[ii + 1] - timesList[ii])/2 + (timesList[ii] - timesList[ii-1])/2 ;
                  Info << "\tdCAD: " << dCAD << "\t" << "HT: ";
                  forAll(WHFBoundary, patchI)
                  {
                      scalarField& WEFI = WEFBoundary[patchI];
                      const scalarField& WHFI = WHFBoundary[patchI];
                      const scalarField& sf = currentSourceMesh.magSf().boundaryField()[patchI];
                      const scalarField patchHeatExch = WHFI*sf*dt/dCAD;
                      scalar totalPatchHeatExch = sum(patchHeatExch);
                      Info << round(totalPatchHeatExch) << ", ";
                      outFile << totalPatchHeatExch << "\t";
                      WEFI = WEFI - WHFI*dt;
                  }
              }
              first = false;
              outFile << endl;
              Info << endl;
          }
          // compute avearge wall heat flux
          forAll(WEFBoundary, patchI)
          {
              fileName  outputFilePath("constant/"+currentRegionName+"/averageHT_"+patches[patchI].name()+".txt");
              OFstream outFile3(outputFilePath);
              scalarField& WEFI = WEFBoundary[patchI];
              const scalarField& sf = currentSourceMesh.magSf().boundaryField()[patchI];
              outFile1 << sum(WEFI*sf) << "\t";
              Info << sum(WEFI*sf) << "\t";
              WEFI = WEFI / (tEnd - t0);
              Info << sum(WEFI*sf) << "\t";
              outFile3 << "q           nonuniform List<scalar>" << endl;
              outFile3 << WEFI << endl;
              outFile3.closed();
          }    
          Info << endl;
          WEF.write();
      } 
}

int mappingOldProcedure
(
  const bool test, 
  const wordList regionNames, 
  const bool piston, 
  const word casePath,
  const word oldCHTCase,
  const scalarList timesListOldCHT
)
{
  wordList fieldsToCopy({"p","T","betav","cycle*"});

  // move p & T & betav field in dummy directory to avoid mapping
  forAll(regionNames,region)
  {
    runCommand("mkdir " + casePath + "0/" + regionNames[region] + "_bkp", test);
    forAll(fieldsToCopy,field)
    {
      runCommand("mv " + casePath + "0/" + regionNames[region] + "/" + fieldsToCopy[field] + " " + casePath + "0/" + regionNames[region] + "_bkp/", test);
    }
  }


  forAll(regionNames,region)
  {
    string copyTOld = "cp " + casePath + "/../../system/0AusiliaryCht/TOld " + casePath + "0/" + regionNames[region];
    runCommand(copyTOld, test);

    string copy0= "cp " + oldCHTCase + "/" + Foam::name(timesListOldCHT[0]) + "/"+ regionNames[region] +"/T " + oldCHTCase + "/" + Foam::name(timesListOldCHT[0]) + "/"+ regionNames[region] +"/TOld";
    runCommand(copy0, test);

    // map from flow simulation
    string map = "mapFields " +  oldCHTCase + " -sourceTime latestTime "  
        + " -consistent -targetRegion " + regionNames[region] + " -sourceRegion " + regionNames[region]
        + " > " + casePath + "log.mapOld_" + regionNames[region]  + "  -case " + casePath;
    runCommand(map, test);

  }

  forAll(regionNames,region)
  {
    forAll(fieldsToCopy,field)
    {
      runCommand("mv " + casePath + "0/" + regionNames[region] + "_bkp/" + fieldsToCopy[field] + " " + casePath + "0/" +regionNames[region] + "/" , test);
    }
    runCommand("rm -r " + casePath + "0/" + regionNames[region]+ "_bkp ", test);
  }

  return 0;
}

int main(int argc, char *argv[])
{
  #include "setupEngineCHT.H"
  // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

  if(postProcessWHF && !piston)
  {
    if(coldFlow)
    {
      cmd = "cp " + firstColdFlowCase + "/constant/dynamicMeshDict " + coldFlowCase + "/constant"; 
      label i1 = runCommand(cmd, test); 
      if(i1 != 0)
      {
          Info << "Error " << cmd << "aborted" << endl;
          return 1;
      }  
      forAll(timesListColdFlow, timeI)
      {

          cmd = "coldEngineDyMFoam  -case " + coldFlowCase + " -postProcess -func wallHeatFlux -time " + Foam::name(timesListColdFlow[timeI]);
          label i2 = runCommand(cmd, test); 
          if(i2 != 0)
          {
              Info << "Error " << cmd << "aborted" << endl;
              return 1;
          }  
      }    
    }
    if(combustion)
    {
      forAll(timesListCombustion, timeI)
      {
          string cmd = "coldEngineDyMFoam  -case " + combustionCase + " -postProcess -func wallHeatFlux -time " + Foam::name(timesListCombustion[timeI]);
          label i3 = runCommand(cmd, test);  
          if(i3 != 0)
          {
              Info << "Error " << cmd << "aborted" << endl;
              return 1;
          } 
      }     
    }
  }
  if(mapping)
  {
    if(!piston)
    {
      runCommand("rm -r " + casePath + "/0", test);

      label i1 = runCommand("cp -r " + casePath + "/0.orig " + casePath + "/0", test);
      if(i1 != 0)
      {
          Info << "Error " << i1 << "aborted" << endl;
          return 1;
      } 
    }
    else
    {
      label i1 = runCommand("cp -r " + casePath + "/0.orig/piston " + casePath + "/0/", test);
      if(i1 != 0)
      {
          Info << "Error " << i1 << "aborted" << endl;
          return 1;
      } 
    }
    if(coldFlow)
    {
      label i4 = mappingProcedure(test, nProcessors, timesListColdFlow, coldFlowCase, false, regionNames, piston, runTime, EVC,casePath, cycleNumber);
      if(i4 != 0)
      {
          Info << "Error mappingProcedure aborted" << endl;
          return 1;
      } 
    }
    if(combustion)
    {
      label i5 = mappingProcedure(test, nProcessors, timesListCombustion, combustionCase, true, regionNames, piston, runTime, EVC,casePath, cycleNumber);
      if(i5 != 0)
      {
          Info << "Error mappingProcedure aborted" << endl;
          return 1;
      }
    }
  }

  if(linerPostProcess && !piston)
  {
    forAll(linerRegionNames,regionI)
    {
    postProcessLinerPatch(linerRegionNames[regionI],runTime,pistonOffset, timesListInternal, EVC, test, casePath);

    }
  }

  if(computationAverageHT)
  {
    computeAverageHT(regionNames, runTime, timesListColdFlow, false, EVC, casePath);
    computeAverageHT(regionNames, runTime, timesListInternal, true, EVC, casePath);
  }

  // If cycle number = 0 keep the user defined TOld
  if(mapOld && cycleNumber != 0)
  {
    int i5 = mappingOldProcedure(test, regionNames, piston, casePath, oldCHTCase, timesListOldCHT);
    if(i5 != 0)
    {
        Info << "Error mappingProcedure aborted" << endl;
        return 1;
    }
  }
  return 0;
}