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
    createFullCycleCase

Description
    Create a "fullCycleCase" directory to allow the post-processing of
    full-cycle simulations as a single global case.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "multiCycleEngineTime.H"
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
        Info << "Running " << cmd << endl;
        label kk = system(cmd);
        return kk;
    }

}

label copyMapFieldDict(const word fullCycleCase, const word regionNames, bool test)
{

            string copyDict = "cp " + fullCycleCase;
            copyDict += "/../../../system/coldFlowMapFieldsDicts/mapFieldsDict."; 
            copyDict += regionNames + " " + fullCycleCase + "/system/mapFieldsDict";
            label run0 = runCommand(copyDict, test);
            if (run0 != 0)
            {
                return 1;
            }

            return 0;
}

std::vector<string> readSamples(const fileName filePath)
{
    std::ifstream file(filePath);  // Open the file
    std::vector<string> lines;     // Vector to store lines
    std::string line;

    if (!file) {
        Info << "Error opening file!" << endl;
    }

    while (std::getline(file, line)) {  // Read line by line
        lines.push_back(line);
    }

    file.close();  // Close the file
    return lines;
}

void writeMergedField(fileName linerPath, fileName cylinderCoverPath,fileName outputFile)
{
    std::vector<string> pointsFromLinerFile = readSamples(linerPath);    
    std::vector<string> pointsFromCylinderCoverFile = readSamples(cylinderCoverPath);

    const label nPointsLiner = stoi(pointsFromLinerFile[1]);
    const label nPointsCC = stoi(pointsFromCylinderCoverFile[1]);

    std::vector<string> pointsFromLiner(pointsFromLinerFile.begin() + 3 ,pointsFromLinerFile.end() -1);
    std::vector<string> pointsFromCC(pointsFromCylinderCoverFile.begin() + 3 ,pointsFromCylinderCoverFile.end() -1);

    pointsFromLiner.insert(pointsFromLiner.end(),pointsFromCC.begin(),pointsFromCC.end());

    std::ofstream file(outputFile);
    file << "\n" << Foam::name(nPointsCC + nPointsLiner) << "\n" << "(" << "\n";
    for (const std::string& line : pointsFromLiner) 
    {
        file << line << "\n";  // Each number is written on a new line
    }
    file << ")" << "\n";
    //file.close();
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


int main(int argc, char *argv[])
{
    #include "mapCHTToFlow.H"
    // int end = timeDirs.size();
    // int start = 0;
    const string sampleDir = casePath + "/constant/linerTemperatureData";
    const string sampleDir0 = sampleDir + "/" + Foam::name(timesListCHT[0]);

    string createSampleDict = "mkdir -p " + sampleDir0;
    runCommand(createSampleDict, test);
    
    const fileName linerPath(casePath + "postProcessing/linerSample/"+latestTimeName+"/liner/points");
    const fileName cylinderCoverPath(casePath + "postProcessing/cylinderCoverSample/"+latestTimeName+"/liner/points");
    if(test)
    {
        Info << "Write merged path " << linerPath << " " << cylinderCoverPath << " " << sampleDir0 +"/../points" << endl;
    }
    else
    {
        writeMergedField(linerPath, cylinderCoverPath, sampleDir0 +"/../points");
    }

    const fileName linerTPath(casePath + "postProcessing/linerSample/"+latestTimeName+"/liner/scalarField/T");
    const fileName cylinderCoverTPath(casePath + "postProcessing/cylinderCoverSample/"+latestTimeName+"/liner/scalarField/T");
    if (test)
    {
        Info << "Write merged path " << linerTPath << " " << cylinderCoverTPath << " " << sampleDir0 +"/T" << endl;

    }
    else
    {
        writeMergedField(linerTPath, cylinderCoverTPath, sampleDir0 +"/T");
    }


    for(int ii = 0; ii <= 720; ii ++)
    {
        scalar time = runTime.userTimeToTime(ii);
        string newDir;
        if(ii > 0)
        {
            newDir = sampleDir +"/" + Foam::name(time);
        }
        else
        {
            string time0 = "-360";
            newDir = sampleDir +"/" + time0;           
        }
        string cmd = "mkdir " + newDir;
        label runi = runCommand(cmd, test);
        if (runi != 0)
        {
        return 1;
        }

        cmd = "ln -s " + sampleDir0 +"/T " + newDir + "/";
        runi = runCommand(cmd, test);
        if (runi != 0)
        {
        return 1;
        }
    }

    string rmColdFlowT = "rm -r " + coldFlowCaseNew + "/constant/linerTemperatureData";
    runCommand(rmColdFlowT, test);


    string rmCombustionT = "rm -r " + combustionCaseNew + "/constant/linerTemperatureData";
    runCommand(rmCombustionT, test);


    string cmd = "ln -s " + sampleDir + " " + coldFlowCaseNew + "/constant/";
    label run0 = runCommand(cmd, test);
    if (run0 != 0)
    {
    return 1;
    }

    cmd = "ln -s " + sampleDir + " " + combustionCaseNew + "/constant/";
    label run1 = runCommand(cmd, test);
    if (run1 != 0)
    {
    return 1;
    }

    // string replaceCycleT = "sed -i -e 's/cycle0" + Foam::name(cycleNumber) + "/cycle0" + Foam::name(cycleNumber + 1)  + "/g' " + combustionCaseNew + "/" + Foam::name(timesListCHT[0]) + "/T";
    // run1 = runCommand(replaceCycleT, test);
    // if (run1 != 0)
    // {
    // return 1;
    // }

    forAll(regionNames,region)
    {
        label run0  = copyMapFieldDict(targetCase,regionNames[region], test);
        if (run0 != 0)
        {
        return 1;
        }

        scalar pistonPosition = 0;

        if(regionNames[region] == "piston")
        {
            pistonPosition = runTime.pistonPosition(coldFlow0Time);
            Pout << pistonPosition << endl;

            string transformPoint = "transformPoints -region piston -translate '(0 0 " + Foam::name(-pistonPosition)+")' -case " + casePath;
            runCommand(transformPoint,test);
        }

        string caseToMap = "mapFields " + casePath + " -case " +  targetCase + " -sourceTime latestTime" + " -mapMethod mapNearest -sourceRegion " + regionNames[region];

        label runi = runCommand(caseToMap, test);
        if (runi != 0)
        {
        return 1;
        }

        if(regionNames[region] == "piston")
        {
            string transformPointReverse = "transformPoints -region piston -translate '(0 0 "  + Foam::name(pistonPosition)+")' -case " + casePath;
            runCommand(transformPointReverse,test);
        }

    }

    label run2  = copyMapFieldDict(targetCase,"internal", test);
    if (run2 != 0)
    {
    return 1;
    }
    string mapCylinder = "engineMapFieldsExt " + combustionCaseOld + " -sourceTime latestTime -case " + targetCase + " -targetCellSet cylinderCells -mapMethod cellPointInterpolate";
    label run3 = runCommand(mapCylinder, test);
    if (run3 != 0)
    {
    return 1;
    }

    string mapIntake = "engineMapFieldsExt " + coldFlowSourceCase + " -sourceTime latestTime -case " + targetCase + " -targetCellSet intakeCells -mapMethod cellPointInterpolate";
    label run4 = runCommand(mapIntake, test);
    if (run4 != 0)
    {
    return 1;
    }

    string mapExhaust = "engineMapFieldsExt " + coldFlowSourceCase + " -sourceTime latestTime -case " + targetCase + " -targetCellSet exhaustCells -mapMethod cellPointInterpolate";
    label run5 = runCommand(mapExhaust, test);
    if (run5 != 0)
    {
    return 1;
    }
    
    string cpSetFields = "cp " + casePath + "/../../system/coldFlow/setFieldsDicts/setFieldsDict " + targetCase + "/system";
    label run6 = runCommand(cpSetFields, test);
    if (run6 != 0)
    {
    return 1;
    }

    return 0;
}


// ************************************************************************* //
