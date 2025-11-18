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

int main(int argc, char *argv[])
{
  #include "cloneFullCycleCase.H"
  // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

  string makeNewCase = "mkdir " + targetCase;
  label i0 = runCommand(makeNewCase,test);

  if(i0 != 0)
  {
      Info << "Error " << makeNewCase << "aborted" << endl;
      return 1;
  }

  string copy = "cp " + sourceCase + "/*.sh " + targetCase;
  label i11 = runCommand(copy,test);

  if(i11 != 0)
  {
      Info << "Error " << copy << "aborted" << endl;
      return 1;
  }

  forAll(toCopy,ii)
  {
    string copy = "cp -r " + sourceCase + "/" + toCopy[ii] + " " + targetCase;
    label i1 = runCommand(copy,test);

    if(i1 != 0)
    {
        Info << "Error " << copy << endl;
    }
  }

  forAll(casesTime,ii)
  {
    string makecaseDir = "mkdir " + targetCase + "/case0" + Foam::name(casesTime[ii]);
    label i2 = runCommand(makecaseDir,test);

    if(i2 != 0)
    {
        Info << "Error " << makecaseDir << "aborted" << endl;
        return 1;
    }

    string copy = "cp -r " + sourceCase + "/case0" + Foam::name(casesTime[ii]) + "/" + Foam::name(casesTime[ii])
                  + " " + targetCase + "/case0" + Foam::name(casesTime[ii]);
    label i3 = runCommand(copy,test);

    if(i3 != 0)
    {
        Info << "Error " << copy << "aborted" << endl;
        return 1;
    }

    copy = "cp -r " + sourceCase + "/case0" + Foam::name(casesTime[ii]) + "/constant " 
                 + targetCase + "/case0" + Foam::name(casesTime[ii]);
    label i4 = runCommand(copy,test);

    if(i4 != 0)
    {
        Info << "Error " << copy << "aborted" << endl;
        return 1;
    }

    copy = "cp -r " + sourceCase + "/case0" + Foam::name(casesTime[ii]) + "/system "
                  + targetCase + "/case0" + Foam::name(casesTime[ii]);

    label i5 = runCommand(copy,test);

    if(i5 != 0)
    {
        Info << "Error " << copy << "aborted" << endl;
        return 1;
    }

  }

  return 0;
}