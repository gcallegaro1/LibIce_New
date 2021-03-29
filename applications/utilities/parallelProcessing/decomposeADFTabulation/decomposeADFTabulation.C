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
#include "scalarIOField.H"
#include "scalarIOList.H"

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
#   include "createTime.H"

    const bool test = args.optionFound("test");
    const bool ADF = true;

//    IFstream controlFile(args.path()/"tableProperties");

    IFstream tablePropFile(args.path()/"tableProperties");
    dictionary tableProp(tablePropFile);

    label nSubDomains = readLabel(tableProp.lookup("numberOfSubDomainsCFD"));

    label nPressureLevels = readLabel(tableProp.lookup("nPressureLevelsCFD"));
    label nTemperatureLevels = readLabel(tableProp.lookup("nTemperatureLevelsCFD"));

    if(nPressureLevels * nTemperatureLevels != nSubDomains)
    {
        FatalError
            << args.executable() << " nSubDomains = " << nSubDomains
            << ", not equal to nPressureLevels * nTemperatureLevels = " << nPressureLevels*nTemperatureLevels
            << ", please check the definition" << abort(FatalError);
    }


/*
    wordList tableNames(0);

    if(decomposeTableDict.found("tableNames"))
    {
        tableNames = wordList(decomposeTableDict.lookup("tableNames"));
    }
    else
    {
        tableNames.setSize(nSubDomains);

        forAll(tableNames, namei)
        {
            tableNames[namei] = runTime.caseName() + "-" + Foam::name(namei+1);
        }

        Info << "tableNames = " << tableNames << endl;
    }

    wordList decomposedFields(decomposeTableDict.lookup("decomposedFields"));
    Switch reconstructSegregated(decomposeTableDict.lookup("reconstructSegregated"));
*/

    wordList outputSpecies(tableProp.lookup("outputSpecies"));

    Switch includeNOx(tableProp.lookup("includeNOx"));
    scalarField NOxValues(0);
    scalar ZMinForNOx(0);
    scalar ZMaxForNOx(0);

    wordList fieldsToReconstruct(0);

    {

        label curSize = fieldsToReconstruct.size();
        fieldsToReconstruct.setSize(curSize+1);
        fieldsToReconstruct[curSize] = "cDot";

        curSize = fieldsToReconstruct.size();
        fieldsToReconstruct.setSize(curSize+1);
        fieldsToReconstruct[curSize] = "cMax";

        curSize = fieldsToReconstruct.size();
        fieldsToReconstruct.setSize(curSize+1);
        fieldsToReconstruct[curSize] = "cMin";

        curSize = fieldsToReconstruct.size();
        fieldsToReconstruct.setSize(curSize+1);
        fieldsToReconstruct[curSize] = "ITau";

        curSize = fieldsToReconstruct.size();
        fieldsToReconstruct.setSize(curSize+1);
        fieldsToReconstruct[curSize] = "pvTime";

        curSize = fieldsToReconstruct.size();
        fieldsToReconstruct.setSize(curSize+1);
        fieldsToReconstruct[curSize] = "tableSh";

        curSize = fieldsToReconstruct.size();
        fieldsToReconstruct.setSize(curSize+1);
        fieldsToReconstruct[curSize] = "tauDly";

        curSize = fieldsToReconstruct.size();
        fieldsToReconstruct.setSize(curSize+1);
        fieldsToReconstruct[curSize] = "virtualSpecies0";

        curSize = fieldsToReconstruct.size();
        fieldsToReconstruct.setSize(curSize+1);
        fieldsToReconstruct[curSize] = "virtualSpecies1";

        curSize = fieldsToReconstruct.size();
        fieldsToReconstruct.setSize(curSize+1);
        fieldsToReconstruct[curSize] = "virtualSpecies2";

        curSize = fieldsToReconstruct.size();
        fieldsToReconstruct.setSize(curSize+1);
        fieldsToReconstruct[curSize] = "virtualSpecies3";

        curSize = fieldsToReconstruct.size();
        fieldsToReconstruct.setSize(curSize+1);
        fieldsToReconstruct[curSize] = "virtualSpecies4";

        curSize = fieldsToReconstruct.size();
        fieldsToReconstruct.setSize(curSize+1);
        fieldsToReconstruct[curSize] = "virtualSpecies5";

        curSize = fieldsToReconstruct.size();
        fieldsToReconstruct.setSize(curSize+1);
        fieldsToReconstruct[curSize] = "virtualSpecies6";

        for(label kk = 0; kk < outputSpecies.size(); kk++)
        {
            label curSize = fieldsToReconstruct.size();
            fieldsToReconstruct.setSize(curSize+1);
            fieldsToReconstruct[curSize] = "outputSpecies"+outputSpecies[kk];
        }

        if(includeNOx)
        {
            curSize = fieldsToReconstruct.size();
            fieldsToReconstruct.setSize(curSize+1);
            fieldsToReconstruct[curSize] = "NOxMax";

            curSize = fieldsToReconstruct.size();
            fieldsToReconstruct.setSize(curSize+1);
            fieldsToReconstruct[curSize] = "NOxDotPV";

            curSize = fieldsToReconstruct.size();
            fieldsToReconstruct.setSize(curSize+1);
            fieldsToReconstruct[curSize] = "NOxDotNO";

            NOxValues = scalarField(tableProp.lookup("NOxValues"));
            ZMinForNOx = readScalar(tableProp.lookup("ZMinForNOx"));
            ZMaxForNOx = readScalar(tableProp.lookup("ZMaxForNOx"));
        }
    }

    if(ADF)
    {
        forAll(fieldsToReconstruct, i)
        {
            word curField = fieldsToReconstruct[i];
            word ADFField = "ADF"+curField;
            fieldsToReconstruct[i] = ADFField;
        }
    }


    fileName tablePath = args.path();

/*
    PtrList<scalarIOList> masterFields(fieldsToReconstruct.size());
    forAll(masterFields, kk)
    {

        Info << "reading master field " << fieldsToReconstruct[kk] << endl;

        masterFields.set
        (
            kk,
            new scalarIOList
            (
                IOobject
                (
                    fieldsToReconstruct[kk],
                    runTime.constant(),
                    runTime,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            )
        );

    }
*/

    scalarField pValues(tableProp.lookup("pValues"));
    scalarField tValues(tableProp.lookup("tValues"));
    scalarField z2Values(tableProp.lookup("z2Values"));
    scalarField ChiValues(tableProp.lookup("ChiInterval"));
    scalarField zValues(tableProp.lookup("zValues"));
    scalarField cValues(tableProp.lookup("cValues"));

    PtrList<scalarField> procPValues(nPressureLevels);
    PtrList<scalarField> procTValues(nTemperatureLevels);

    PtrList<scalarField> procPValuesForInterpolation(nPressureLevels);
    PtrList<scalarField> procTValuesForInterpolation(nTemperatureLevels);

    label pValuesSize = pValues.size();
    label tValuesSize = tValues.size();

    label procPSize = pValuesSize/nPressureLevels;

    if(procPSize < 1)
    {
        FatalError
            << args.executable() << " nPressureLevels is too high, please reduce its value" << abort(FatalError);
    }

    label procTSize = tValuesSize/nTemperatureLevels;

    if(procTSize < 1)
    {
        FatalError
            << args.executable() << " nTemperatureLevels is too high, please reduce its value" << abort(FatalError);
    }

    Info << "proc p size = " << procPSize << endl;
    Info << "proc t size = " << procTSize << endl;

    Info << "pValuesSize = " << pValuesSize << endl;
    Info << "tValuesSize = " << tValuesSize << endl;

    label totalPValuesSize = 0;
    label totalTValuesSize = 0;

    Info << "setting arrays" << endl;

    forAll(procPValues, pi)
    {
        if(pi < procPValues.size() - 1)
        {

            procPValues.set
            (
                pi,
                new scalarField(procPSize, 0)
            );

            forAll(procPValues[pi], ppi)
            {
                procPValues[pi][ppi] = pValues[totalPValuesSize+ppi];
            }

            totalPValuesSize += procPSize;

        }
        else
        {

            procPValues.set
            (
                pi,
                new scalarField(pValuesSize-totalPValuesSize, 0)
            );

            forAll(procPValues[pi], ppi)
            {
                procPValues[pi][ppi] = pValues[totalPValuesSize+ppi];
            }

            totalPValuesSize += procPSize;

        }
    }

    forAll(procPValuesForInterpolation, pi)
    {

        if(pi == 0)
        {
            procPValuesForInterpolation.set
            (
                pi,
                new scalarField(procPValues[pi].size()+1, 0)
            );

            forAll(procPValues[pi], ppi)
            {
                procPValuesForInterpolation[pi][ppi] = procPValues[pi][ppi];
            }

            procPValuesForInterpolation[pi][procPValues[pi].size()] = procPValues[pi+1][0];

        }
        else if(pi == procPValuesForInterpolation.size() - 1)
        {
            procPValuesForInterpolation.set
            (
                pi,
                new scalarField(procPValues[pi].size()+1, 0)
            );

            procPValuesForInterpolation[pi][0] = procPValues[pi-1][procPValues[pi-1].size()-1];

            forAll(procPValues[pi], ppi)
            {
                procPValuesForInterpolation[pi][ppi+1] = procPValues[pi][ppi];
            }

        }
        else
        {
            procPValuesForInterpolation.set
            (
                pi,
                new scalarField(procPValues[pi].size()+2, 0)
            );

            procPValuesForInterpolation[pi][0] = procPValues[pi-1][procPValues[pi-1].size()-1];

            forAll(procPValues[pi], ppi)
            {
                procPValuesForInterpolation[pi][ppi+1] = procPValues[pi][ppi];
            }

            label curSize = procPValuesForInterpolation[pi].size();

            procPValuesForInterpolation[pi][curSize-1] = procPValues[pi+1][0];

        }
    }

    forAll(procTValues, ti)
    {
        if(ti < procTValues.size() - 1)
        {

            procTValues.set
            (
                ti,
                new scalarField(procTSize, 0)
            );

            forAll(procTValues[ti], tti)
            {
                procTValues[ti][tti] = tValues[totalTValuesSize+tti];
            }

            totalTValuesSize += procTSize;

        }
        else
        {
            procTValues.set
            (
                ti,
                new scalarField(tValuesSize-totalTValuesSize, 0)
            );

            forAll(procTValues[ti], tti)
            {
                procTValues[ti][tti] = tValues[totalTValuesSize+tti];
            }

            totalTValuesSize += procTSize;

        }
    }

    forAll(procTValuesForInterpolation, pi)
    {

        if(pi == 0)
        {
            procTValuesForInterpolation.set
            (
                pi,
                new scalarField(procTValues[pi].size()+1, 0)
            );

            forAll(procTValues[pi], ppi)
            {
                procTValuesForInterpolation[pi][ppi] = procTValues[pi][ppi];
            }

            procTValuesForInterpolation[pi][procTValues[pi].size()] = procTValues[pi+1][0];

        }
        else if(pi == procTValuesForInterpolation.size() - 1)
        {
            procTValuesForInterpolation.set
            (
                pi,
                new scalarField(procTValues[pi].size()+1, 0)
            );

            procTValuesForInterpolation[pi][0] = procTValues[pi-1][procTValues[pi-1].size()-1];

            forAll(procTValues[pi], ppi)
            {
                procTValuesForInterpolation[pi][ppi+1] = procTValues[pi][ppi];
            }

        }
        else
        {
            procTValuesForInterpolation.set
            (
                pi,
                new scalarField(procTValues[pi].size()+2, 0)
            );

            procTValuesForInterpolation[pi][0] = procTValues[pi-1][procTValues[pi-1].size()-1];

            forAll(procTValues[pi], ppi)
            {
                procTValuesForInterpolation[pi][ppi+1] = procTValues[pi][ppi];
            }

            label curSize = procTValuesForInterpolation[pi].size();

            procTValuesForInterpolation[pi][curSize-1] = procTValues[pi+1][0];

        }
    }

    Info << "procTValues = " << procTValues << endl;
    Info << "procPValues = " << procPValues << endl;

    Info << "procPValuesForInterpolation = \n" << procPValuesForInterpolation << endl;
    Info << "procTValuesForInterpolation = \n" << procTValuesForInterpolation << endl;

    PtrList<scalarField> procPIntervals(nSubDomains);
    PtrList<scalarField> procTIntervals(nSubDomains);

    PtrList<scalarField> procPIntervalsForInterpolation(nSubDomains);
    PtrList<scalarField> procTIntervalsForInterpolation(nSubDomains);

    label curProcIndex = 0;

    forAll(procPValues, pi)
    {
        forAll(procTValues, ti)
        {
            procPIntervals.set
            (
                curProcIndex,
                new scalarField(procPValues[pi])
            );

            procTIntervals.set
            (
                curProcIndex,
                new scalarField(procTValues[pi])
            );

            {
                if(pi > 0 && pi < procPValues.size() - 1)
                {

                    Info << "intermediate pi" << endl;

                    procPIntervalsForInterpolation.set
                    (
                        curProcIndex,
                        new scalarField(procPValues[pi].size() + 2, 0)
                    );
                    label curSize = procPIntervalsForInterpolation[curProcIndex].size();
                    procPIntervalsForInterpolation[curProcIndex][0] = procPValues[pi-1][procPValues[pi-1].size()-1];
                    procPIntervalsForInterpolation[curProcIndex][curSize-1] = procPValues[pi+1][0];
                    for(label kk = 1; kk < curSize-1; kk++)
                    {
                        procPIntervalsForInterpolation[curProcIndex][kk] = procPValues[pi][kk-1];
                    }

                }
                else
                {

                    procPIntervalsForInterpolation.set
                    (
                        curProcIndex,
                        new scalarField(procPValues[pi].size() + 1, 0)
                    );

                    Info << "pi =  " << pi << ", size = " << procPIntervalsForInterpolation[curProcIndex].size() << endl;

                    if(pi == 0)
                    {
                        label curSize = procPIntervalsForInterpolation[curProcIndex].size();
                        procPIntervalsForInterpolation[curProcIndex][curSize-1] = procPValues[pi+1][0];
                        for(label kk = 0; kk < curSize-1; kk++)
                        {
                            procPIntervalsForInterpolation[curProcIndex][kk] = procPValues[pi][kk];
                        }
                    }
                    else
                    {
                        label curSize = procPIntervalsForInterpolation[curProcIndex].size();
                        procPIntervalsForInterpolation[curProcIndex][0] = procPValues[pi-1][procPValues[pi-1].size() - 1];
                        for(label kk = 1; kk < curSize; kk++)
                        {
                            procPIntervalsForInterpolation[curProcIndex][kk] = procPValues[pi][kk-1];
                        }

                    }
                }
            }

            {
                if(ti > 0 && ti < procTValues.size() - 1)
                {

                    Info << "intermediate ti" << endl;

                    procTIntervalsForInterpolation.set
                    (
                        curProcIndex,
                        new scalarField(procTValues[ti].size() + 2, 0)
                    );
                    label curSize = procTIntervalsForInterpolation[curProcIndex].size();
                    procTIntervalsForInterpolation[curProcIndex][0] = procTValues[ti-1][procTValues[ti-1].size()-1];
                    procTIntervalsForInterpolation[curProcIndex][curSize-1] = procTValues[ti+1][0];
                    for(label kk = 1; kk < curSize-1; kk++)
                    {
                        procTIntervalsForInterpolation[curProcIndex][kk] = procTValues[ti][kk-1];
                    }

                }
                else
                {

                    procTIntervalsForInterpolation.set
                    (
                        curProcIndex,
                        new scalarField(procTValues[ti].size() + 1, 0)
                    );

                    Info << "ti =  " << ti << ", size = " << procTIntervalsForInterpolation[curProcIndex].size() << endl;

                    if(ti == 0)
                    {
                        label curSize = procTIntervalsForInterpolation[curProcIndex].size();
                        procTIntervalsForInterpolation[curProcIndex][curSize-1] = procTValues[ti+1][0];
                        for(label kk = 0; kk < curSize-1; kk++)
                        {
                            procTIntervalsForInterpolation[curProcIndex][kk] = procTValues[ti][kk];
                        }
                    }
                    else
                    {
                        label curSize = procTIntervalsForInterpolation[curProcIndex].size();
                        procTIntervalsForInterpolation[curProcIndex][0] = procTValues[ti-1][procTValues[ti-1].size() - 1];
                        for(label kk = 1; kk < curSize; kk++)
                        {
                            procTIntervalsForInterpolation[curProcIndex][kk] = procTValues[ti][kk-1];
                        }

                    }
                }
            }

            curProcIndex++;
        }

    }

    Info << "procPIntervals = " << procPIntervals << endl;
    Info << "procPIntervalsForTabulation = " << procPIntervalsForInterpolation << endl;

    Info << "procTIntervals = " << procTIntervals << endl;
    Info << "procTIntervalsForTabulation = " << procTIntervalsForInterpolation << endl;

    #include "decomposeADF.H"

    IOdictionary parallelTableProperties
    (
        IOobject
        (
            "dictgen",
            runTime.constant(),
            runTime,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    parallelTableProperties.add("procPIntervals", procPIntervals);
    parallelTableProperties.add("procPIntervalsForInterpolation", procPIntervalsForInterpolation);
    parallelTableProperties.add("procTIntervals", procTIntervals);
    parallelTableProperties.add("procTIntervalsForInterpolation", procTIntervalsForInterpolation);

    parallelTableProperties.add("procTValuesForInterpolation", procTValuesForInterpolation);
    parallelTableProperties.add("procPValuesForInterpolation", procPValuesForInterpolation);

    OFstream dataStream(args.path()/"parallelTableIntervals");

    parallelTableProperties.writeData(dataStream);

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
