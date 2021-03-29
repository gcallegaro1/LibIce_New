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

#include "OFstream.H"
#include "cellModeller.H"


#include "interpolateXY.H"

#include "scalarIOList.H"

#include "OFstream.H"
#include "Ostream.H"
#include "interpolation2DTable.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{

    argList::noParallel();

    argList::addOption
    (
        "ADF",
        "fileName",
        "ADF Case Name"
    );

    argList::addBoolOption
    (
        "onlyADF",
        "decompose only ADF library"
    );

    argList::addBoolOption
    (
        "onePSRTable",
        "use same PSR table for all the ADF cases"
    );

    argList args(argc, argv);

    if (!args.checkRootCase())
    {
        Foam::FatalError.exit();
    }

    bool decomposeADF(false);
    word ADFCaseName("");
    if (args.optionFound("ADF"))
    {
        decomposeADF = true;
        ADFCaseName = args["ADF"];
        Info<< "ADF Case Name is  " << ADFCaseName << endl;
    }

    const bool decomposeOnlyADF = args.optionFound("onlyADF");
    const bool onePSRTable = args.optionFound("onePSRTable");

    #include "createTime.H"

    #include "createSingleCellMesh.H"

    IOdictionary tableGenDict
    (
        IOobject
        (
            "chemistryTableProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    IOdictionary decomposeTableDict
    (
        IOobject
        (
            "decomposeTableDict",
            runTime.system(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    label nSubDomains = readLabel(decomposeTableDict.lookup("numberOfSubDomains"));
    label nPressureLevels = readLabel(decomposeTableDict.lookup("nPressureLevels"));;
    label nTemperatureLevels = readLabel(decomposeTableDict.lookup("nTemperatureLevels"));

    if(nPressureLevels * nTemperatureLevels != nSubDomains)
    {
        FatalError
            << args.executable() << " nSubDomains = " << nSubDomains
            << ", not equal to nPressureLevels * nTemperatureLevels = " << nPressureLevels*nTemperatureLevels << ", please check the definition" << abort(FatalError);
    }

    Info << "Table generator now being decomposed on " << nSubDomains << " processors" << endl;

    scalarField tValues(0);
    scalarField pValues(0);

    fileName tablePropertiesFileName(args.rootPath()+"/"+args.globalCaseName()+"/"+"tableProperties");
    IFstream tablePropertiesFile(tablePropertiesFileName);

    Info << "path = " << args.rootPath()+"/"+args.globalCaseName()+"/"+"tableProperties"  << endl;

    // Check controlFile stream is OK
    if (tablePropertiesFile.good())
    {
        dictionary tableProperties(tablePropertiesFile);
        tValues = scalarField(tableProperties.lookup("tValues"));
        pValues = scalarField(tableProperties.lookup("pValues"));
    }
    else
    {
        tValues = scalarField(tableGenDict.lookup("tValues"));
        pValues = scalarField(tableGenDict.lookup("pValues"));
    }

    label pSize = pValues.size();
    label tSize = tValues.size();

    PtrList<scalarField> pIntervalsInSubDomains(nPressureLevels);
    PtrList<scalarField> tIntervalsInSubDomains(nTemperatureLevels);

    if(nPressureLevels > pSize)
    {
        FatalError
            << args.executable() << " nPressureLevels = " << nPressureLevels
            << " cannot be higher than size of pValues = " << pSize << ", please reduce the value of nPressureLevels at least at " << pSize << abort(FatalError);
    }

    if(nTemperatureLevels > tSize)
    {
        FatalError
            << args.executable() << " nTemperatureLevels = " << nTemperatureLevels
            << " cannot be higher than size of tValues = " << tSize << ", please reduce the value of nTemperatureLevels at least at " << tSize << abort(FatalError);
    }

    if(decomposeADF && decomposeOnlyADF)
    {
        label curProcIndexADF = 0;

        const fileName ADFCasePath = ADFCaseName;

        Time ADFrunTime
        (
            Time::controlDictName,
            args.rootPath(),
            ADFCasePath
        );

        Info << "ADF case name is " << ADFrunTime.caseName() << endl;
        Info << "case name is " << runTime.caseName() << endl;

        #include "createSingleCellMeshADF.H"

        IOdictionary tableGenDict
        (
            IOobject
            (
                "chemistryTableProperties",
                ADFrunTime.constant(),
                ADFMesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );

        fileName tablePropertiesFileName(args.rootPath()+"/"+args.globalCaseName()+"/"+"tableProperties");
        IFstream tablePropertiesFile(tablePropertiesFileName);

        Info << "ADF path = " << args.rootPath()+"/"+args.globalCaseName()+"/"+"tableProperties"  << endl;

        if(tableGenDict.found("pValues"))
        {
            Info << "ADF Found pValues in chemistryTableProperties" << endl;
            pValues = scalarField(tableGenDict.lookup("pValues"));
        }

        if(tableGenDict.found("tValues"))
        {
            Info << "ADF Found tValues in chemistryTableProperties" << endl;
            tValues = scalarField(tableGenDict.lookup("tValues"));
        }


/*
        // Check controlFile stream is OK
        if (tablePropertiesFile.good())
        {
            Info << "ADF Found table properties" << endl;
            dictionary tableProperties(tablePropertiesFile);
            tValues = scalarField(tableProperties.lookup("tValues"));
            pValues = scalarField(tableProperties.lookup("pValues"));
        }
        else
        {
            Info << "ADF NOT Found table properties" << endl;
            tValues = scalarField(tableGenDict.lookup("tValues"));
            pValues = scalarField(tableGenDict.lookup("pValues"));
        }
*/

        pSize = pValues.size();
        tSize = tValues.size();


        label pValuesInSubDomains = pSize / nPressureLevels;
        label tValuesInSubDomains = tSize / nTemperatureLevels;

        label curPSize = 0;
        label curTSize = 0;
        label curPIndex = 0;
        label curTIndex = 0;

        for(label pi = 0; pi < nPressureLevels; pi++)
        {
            pIntervalsInSubDomains.set
            (
                pi,
                new scalarField(pValuesInSubDomains)
            );

            curPSize += pValuesInSubDomains;

        }

        for(label pi = 0; pi < pValues.size()-curPSize; pi++)
        {
            label curSize = pIntervalsInSubDomains[pi].size();
            pIntervalsInSubDomains[pi].setSize(curSize+1);
        }

        for(label pi = 0; pi < nPressureLevels; pi++)
        {
            forAll(pIntervalsInSubDomains[pi], ipp)
            {
                pIntervalsInSubDomains[pi][ipp] = pValues[curPIndex];
                curPIndex++;
            }

        }

        Info << "pValues = " << pValues << endl;
        Info << "pIntervalsInSubDomains = " << pIntervalsInSubDomains << endl;

        for(label ti = 0; ti < nTemperatureLevels; ti++)
        {
            tIntervalsInSubDomains.set
            (
                ti,
                new scalarField(tValuesInSubDomains)
            );

            curTSize += tValuesInSubDomains;

        }

        for(label ti = 0; ti < tValues.size()-curTSize; ti++)
        {
            label curSize = tIntervalsInSubDomains[ti].size();
            tIntervalsInSubDomains[ti].setSize(curSize+1);
        }


        for(label ti = 0; ti < nTemperatureLevels; ti++)
        {
            forAll(tIntervalsInSubDomains[ti], itt)
            {
                tIntervalsInSubDomains[ti][itt] = tValues[curTIndex];
                curTIndex++;
            }

        }

        Info << "tValues = " << tValues << endl;
        Info << "tIntervalsInSubDomains = " << tIntervalsInSubDomains << endl;

        #include "decomposeADFCase.H"
        Info<< "End\n" << endl;


        return 0;
    }


    label pValuesInSubDomains = pSize / nPressureLevels;
    label tValuesInSubDomains = tSize / nTemperatureLevels;

    label curPSize = 0;
    label curTSize = 0;
    label curPIndex = 0;
    label curTIndex = 0;

    for(label pi = 0; pi < nPressureLevels; pi++)
    {
        pIntervalsInSubDomains.set
        (
            pi,
            new scalarField(pValuesInSubDomains)
        );

        curPSize += pValuesInSubDomains;

    }

    for(label pi = 0; pi < pValues.size()-curPSize; pi++)
    {
        label curSize = pIntervalsInSubDomains[pi].size();
        pIntervalsInSubDomains[pi].setSize(curSize+1);
    }

    for(label pi = 0; pi < nPressureLevels; pi++)
    {
        forAll(pIntervalsInSubDomains[pi], ipp)
        {
            pIntervalsInSubDomains[pi][ipp] = pValues[curPIndex];
            curPIndex++;
        }

    }

    Info << "pValues = " << pValues << endl;
    Info << "pIntervalsInSubDomains = " << pIntervalsInSubDomains << endl;

    for(label ti = 0; ti < nTemperatureLevels; ti++)
    {
        tIntervalsInSubDomains.set
        (
            ti,
            new scalarField(tValuesInSubDomains)
        );

        curTSize += tValuesInSubDomains;

    }

    for(label ti = 0; ti < tValues.size()-curTSize; ti++)
    {
        label curSize = tIntervalsInSubDomains[ti].size();
        tIntervalsInSubDomains[ti].setSize(curSize+1);
    }


    for(label ti = 0; ti < nTemperatureLevels; ti++)
    {
        forAll(tIntervalsInSubDomains[ti], itt)
        {
            tIntervalsInSubDomains[ti][itt] = tValues[curTIndex];
            curTIndex++;
        }

    }

    Info << "tValues = " << tValues << endl;
    Info << "tIntervalsInSubDomains = " << tIntervalsInSubDomains << endl;

    List<fileName> procDirectories(nSubDomains);

    for(label i = 0; i < nSubDomains; i++)
    {
        fileName procDir(runTime.rootPath()/runTime.caseName()+"-"+Foam::name(i));
        rmDir(procDir);
    }

    wordList parCaseNames(nSubDomains);

    for(label i = 0; i < nSubDomains; i++)
    {

        fileName procDir(runTime.rootPath()/runTime.caseName()+"-"+Foam::name(i));
        parCaseNames[i] = runTime.caseName()+"-"+Foam::name(i);
        procDirectories[i] = procDir;
        mkDir(procDir);
        fileName constDir(runTime.rootPath()/runTime.caseName()/"constant");
        fileName systDir(runTime.rootPath()/runTime.caseName()/"system");
        fileName startDir(runTime.rootPath()/runTime.caseName()/"0");
        cp(constDir, procDir);
        cp(systDir, procDir);
        cp(startDir, procDir);
    }

    label curProcIndex = 0;

    word tableName = tableGenDict.lookup("tableName");

    wordList parTableNames(nSubDomains);

    for(label ip = 0; ip < nPressureLevels; ip++)
    {
        for(label it = 0; it < nTemperatureLevels; it++)
        {

            fileName procFile(procDirectories[curProcIndex]);

            fileName rootDirProc(args.rootPath());

            Time runTimeProc
            (
                Time::controlDictName,
                rootDirProc,
                procFile
            );

            #include "createSingleCellMeshProc.H"

            IOdictionary tableGenDict
            (
                IOobject
                (
                    "chemistryTableProperties",
                    runTimeProc.constant(),
                    procMesh,
                    IOobject::MUST_READ
                )
            );

            tableGenDict.remove("tValues");
            tableGenDict.remove("pValues");

            tableGenDict.add("nPValues", pIntervalsInSubDomains[ip].size());
            tableGenDict.add("nTValues", tIntervalsInSubDomains[it].size());

            forAll(tIntervalsInSubDomains[it], tii)
            {
                word entry = "tValue"+Foam::name(tii);
                tableGenDict.remove(entry);
                tableGenDict.add(entry, tIntervalsInSubDomains[it][tii]);
            }

            forAll(pIntervalsInSubDomains[ip], pii)
            {
                word entry = "pValue"+Foam::name(pii);
                tableGenDict.remove(entry);
                tableGenDict.add(entry, pIntervalsInSubDomains[ip][pii]);
            }

            parTableNames[curProcIndex] = tableName+"-"+Foam::name(curProcIndex);


            tableGenDict.remove("tableName");
            tableGenDict.add("tableName", parTableNames[curProcIndex]);

//           parTableNames[curProcIndex] = masterPath+"-"+Foam::name(curProcIndex);

            tableGenDict.regIOobject::write();
            curProcIndex++;

        }
    }

    word tableGeneratorName = decomposeTableDict.lookup("tableGeneratorName");
    Switch includeSegregation(decomposeTableDict.lookup("includeSegregation"));
    word tableSegregatorName("");
    if(includeSegregation)
    {
        tableSegregatorName = word(decomposeTableDict.lookup("tableSegregatorName"));
    }
    Switch purgeTables(decomposeTableDict.lookup("purgeTables"));

    {
        fileName parallelTabGen(args.rootPath()/"parallelGenerator." + runTime.caseName());
        OFstream parallelTabGenFile(parallelTabGen);
        for(label i = 0; i < nSubDomains; i++)
        {

            parallelTabGenFile << tableGeneratorName;
            parallelTabGenFile << " -case ";
            parallelTabGenFile << parCaseNames[i];
            parallelTabGenFile << " >";
            parallelTabGenFile <<  parCaseNames[i];
            parallelTabGenFile << ".log.gen &" << endl;

        }
        string cmd = "chmod 755 " + args.rootPath()/"parallelGenerator." + runTime.caseName();
        system(cmd);
    }

    if(includeSegregation)
    {
        fileName parallelTabSeg(args.rootPath()/"segregator." + runTime.caseName());
        OFstream parallelTabSegFile(parallelTabSeg);
        for(label i = 0; i < nSubDomains; i++)
        {

            parallelTabSegFile << tableSegregatorName;
            parallelTabSegFile << " -case ";
            parallelTabSegFile << parCaseNames[i];
            parallelTabSegFile << " >";
            parallelTabSegFile <<  parCaseNames[i];
            parallelTabSegFile << ".log.seg &" << endl;

        }
        string cmd = "chmod 755 " + args.rootPath()/"segregator." + runTime.caseName();
        system(cmd);

    }

    if(includeSegregation)
    {
        fileName parallelTabSeg(args.rootPath()/"segregator." + runTime.caseName());
        OFstream parallelTabSegFile(parallelTabSeg);
        for(label i = 0; i < nSubDomains; i++)
        {

            parallelTabSegFile << tableSegregatorName;
            parallelTabSegFile << " -case ";
            parallelTabSegFile << parCaseNames[i];
            parallelTabSegFile << " >";
            parallelTabSegFile <<  parCaseNames[i];
            parallelTabSegFile << ".log.seg &" << endl;

        }
        string cmd = "chmod 755 " + args.rootPath()/"segregator." + runTime.caseName();
        system(cmd);

    }


    if(purgeTables)
    {
        fileName parallelTabPurge(args.rootPath()/"purge." + runTime.caseName());
        OFstream parallelTabPurgeFile(parallelTabPurge);
        for(label i = 0; i < nSubDomains; i++)
        {


            parallelTabPurgeFile << "rm -rf ";
            parallelTabPurgeFile << parCaseNames[i];
            parallelTabPurgeFile << ".log.gen" << endl;

            parallelTabPurgeFile << "rm -rf ";
            parallelTabPurgeFile << parCaseNames[i];
            parallelTabPurgeFile << ".log.seg" << endl;

            parallelTabPurgeFile << "rm -rf ";
            parallelTabPurgeFile << parCaseNames[i] << endl;

            parallelTabPurgeFile << "rm -rf ";
            parallelTabPurgeFile << parTableNames[i] << endl;


        }
        string cmd = "chmod 755 " + args.rootPath()/"purge." + runTime.caseName();
        system(cmd);

    }

    {

        fileName masterDir(fileName(tableGenDict.lookup("masterDir")).expand());
        word tableName(tableGenDict.lookup("tableName"));

        fileName tablePath(fileName(masterDir/tableName));
        mkDir(tablePath);

/*
        string cmd = "cp -r " + parCaseNames[0] + "/system " + tableName ;

        system(cmd);
*/
        IOdictionary decomposeTableDict
        (
            IOobject
            (
                "decomposer",
                runTime.system(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            )
        );


        decomposeTableDict.add("numberOfSubDomains", nSubDomains);
        decomposeTableDict.add("tableNames",  parTableNames);

        decomposeTableDict.add("reconstructSegregated",  includeSegregation);
        if(tableGeneratorName == "generateDefinedPSRTableNOx")
        {
            decomposeTableDict.add("includeNOx",  "true");
        }
        else
        {
            decomposeTableDict.add("includeNOx",  "false");
        }

        if(nPressureLevels > 1)
        {
            decomposeTableDict.add("decomposeP",  "true");
        }
        else
        {
            decomposeTableDict.add("decomposeP",  "false");
        }

        if(nTemperatureLevels > 1)
        {
            decomposeTableDict.add("decomposeT",  "true");
        }
        else
        {
            decomposeTableDict.add("decomposeT",  "false");
        }
        decomposeTableDict.add("decomposeZ",  "off");
        decomposeTableDict.add("decomposedFields",  scalarField());

        decomposeTableDict.add("nPressureLevels",  nPressureLevels);
        decomposeTableDict.add("nTemperatureLevels",  nTemperatureLevels);

        OFstream dataStream(tablePath/"decomposeTableDict");
        decomposeTableDict.writeData(dataStream);

    }

/*
    if(decomposeADF)
    {
        label curProcIndexADF = 0;
        #include "decomposeADFCase.H"
    }
*/

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
