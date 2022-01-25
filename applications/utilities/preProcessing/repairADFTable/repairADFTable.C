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
#include "cellModeller.H"
#include "flameletCombustionLibrary.H"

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
        "extend",
        "same size for both tables"
    );

    argList::validOptions.insert("Tswitch", "Temperature for switch between PSR and ADF");
    

#   include "setRootCase.H"
#   include "createTime.H"
//#   include "createSingleCellMesh.H"

    const bool test = args.optionFound("test");
    const bool consistent = args.optionFound("consistent");
    const bool extendTable = args.optionFound("extend");

    const bool ADF = true;

    IFstream controlFile(args.path()/"tableProperties");
    dictionary tableProperties(controlFile);

    scalarField cValues(tableProperties.lookup("cValues"));
    scalarField ChiInterval(tableProperties.lookup("ChiInterval"));
    scalarField c2Values(tableProperties.lookup("c2Values"));
    scalarField z2Values(tableProperties.lookup("z2Values"));
    scalarField zValues(tableProperties.lookup("zValues"));
    scalarField tValues(tableProperties.lookup("tValues"));
    scalarField pValues(tableProperties.lookup("pValues"));

    IFstream chemistryTableProperties(args.path()/"constant/chemistryTableProperties");
    dictionary tableGenDictForGeneration(chemistryTableProperties);    
    
  /*  IOdictionary tableGenDictForGeneration
    (
        IOobject
        (
            "chemistryTableProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );*/

    if(tableGenDictForGeneration.found("tValues"))
    {
        tValues = scalarField(tableGenDictForGeneration.lookup("tValues"));    
    }    


 /*   IOdictionary tableGenDict
    (
        IOobject
        (
            "chemistryTablePropertiesForRepair",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );*/
    IFstream chemistryTablePropertiesForRepair(args.path()/"constant/chemistryTablePropertiesForRepair");
    dictionary tableGenDict(chemistryTablePropertiesForRepair); 
    scalar THomogeneous = -GREAT;

    if(tableGenDict.found("THomogeneous"))
    {
        THomogeneous = readScalar(tableGenDict.lookup("THomogeneous"));

        Info << "Homogeneous reactor assumption will be assumed for T < " << THomogeneous << " K" << endl;

    }

    autoPtr<flameletCombustionLibrary> nurseFLibrary
    (
        flameletCombustionLibrary::New
        (
            tableGenDict,
            runTime
        )
    );

    word PSRTableName(tableGenDict.lookup("tableName"));
    fileName PSRFile(PSRTableName);

    fileName rootDirProc(args.rootPath());

    Time runTimePSR
    (
        Time::controlDictName,
        rootDirProc,
        PSRFile
    );

//#   include "createSingleCellMeshPSR.H"

    IFstream controlFilePSR(runTimePSR.path()/"tableProperties");
    dictionary tablePropertiesPSR(controlFilePSR);

    scalarField cValuesPSR(tablePropertiesPSR.lookup("cValues"));
    scalarField zValuesPSR(tablePropertiesPSR.lookup("zValues"));
    scalarField tValuesPSR(tablePropertiesPSR.lookup("tValues"));
    scalarField pValuesPSR(tablePropertiesPSR.lookup("pValues"));

    if(cValuesPSR.size() != cValues.size())
    {
        FatalErrorIn(args.executable()) << "size of PSR cValues " << cValuesPSR.size()
        << " and ADF cValues " << cValues.size() << " are not the same" << abort(FatalError);
    }
    if(zValuesPSR.size() != zValues.size())
    {
        FatalErrorIn(args.executable()) << "size of PSR zValues "
        << zValuesPSR.size() << " and ADF zValues " << zValues.size() << " are not the same" << abort(FatalError);
    }
    if(!extendTable && (tValuesPSR.size() != tValues.size()))
    {
        FatalErrorIn(args.executable()) << "size of PSR tValues "
        << tValuesPSR.size() << " and ADF tValues " << tValues.size() << " are not the same" << abort(FatalError);
    }
    if(pValuesPSR.size() != pValues.size())
    {
        FatalErrorIn(args.executable()) << "size of PSR pValues "
        << pValuesPSR.size() << " and ADF pValues " << pValues.size() << " are not the same" << abort(FatalError);
    }


    label cDotIndex = -1;
    label cMaxIndex = -1;
    label cMinIndex = -1;

    label virtual0Index = -1;
    label virtual1Index = -1;
    label virtual2Index = -1;
    label virtual3Index = -1;
    label virtual4Index = -1;
    label virtual5Index = -1;
    label virtual6Index = -1;

    labelList outputIndexes(nurseFLibrary->outputSpecies().size(), -1);

    wordList fieldsToRepair(0);

    {

        label curSize = fieldsToRepair.size();
        fieldsToRepair.setSize(curSize+1);
        fieldsToRepair[curSize] = "cDot";
        cDotIndex = curSize;

        curSize = fieldsToRepair.size();
        fieldsToRepair.setSize(curSize+1);
        fieldsToRepair[curSize] = "cMax";
        cMaxIndex = curSize;

        curSize = fieldsToRepair.size();
        fieldsToRepair.setSize(curSize+1);
        fieldsToRepair[curSize] = "cMin";
        cMinIndex = curSize;

        curSize = fieldsToRepair.size();
        fieldsToRepair.setSize(curSize+1);
        fieldsToRepair[curSize] = "ITau";

        curSize = fieldsToRepair.size();
        fieldsToRepair.setSize(curSize+1);
        fieldsToRepair[curSize] = "pvTime";

        curSize = fieldsToRepair.size();
        fieldsToRepair.setSize(curSize+1);
        fieldsToRepair[curSize] = "tableSh";

        curSize = fieldsToRepair.size();
        fieldsToRepair.setSize(curSize+1);
        fieldsToRepair[curSize] = "tauDly";

        curSize = fieldsToRepair.size();
        fieldsToRepair.setSize(curSize+1);
        fieldsToRepair[curSize] = "virtualSpecies0";
        virtual0Index = curSize;

        curSize = fieldsToRepair.size();
        fieldsToRepair.setSize(curSize+1);
        fieldsToRepair[curSize] = "virtualSpecies1";
        virtual1Index = curSize;

        curSize = fieldsToRepair.size();
        fieldsToRepair.setSize(curSize+1);
        fieldsToRepair[curSize] = "virtualSpecies2";
        virtual2Index = curSize;

        curSize = fieldsToRepair.size();
        fieldsToRepair.setSize(curSize+1);
        fieldsToRepair[curSize] = "virtualSpecies3";
        virtual3Index = curSize;

        curSize = fieldsToRepair.size();
        fieldsToRepair.setSize(curSize+1);
        fieldsToRepair[curSize] = "virtualSpecies4";
        virtual4Index = curSize;

        curSize = fieldsToRepair.size();
        fieldsToRepair.setSize(curSize+1);
        fieldsToRepair[curSize] = "virtualSpecies5";
        virtual5Index = curSize;

        curSize = fieldsToRepair.size();
        fieldsToRepair.setSize(curSize+1);
        fieldsToRepair[curSize] = "virtualSpecies6";
        virtual6Index = curSize;


        for(label kk = 0; kk < nurseFLibrary->outputSpecies().size(); kk++)
        {
            label curSize = fieldsToRepair.size();
            fieldsToRepair.setSize(curSize+1);
            fieldsToRepair[curSize] = "outputSpecies"+nurseFLibrary->outputSpecies()[kk];
            outputIndexes[kk] = curSize;
        }
    }


    wordList PSRFieldNames(fieldsToRepair);

    if(ADF)
    {
        forAll(fieldsToRepair, i)
        {
            word curField = fieldsToRepair[i];
            word ADFField = "ADF"+curField;
            fieldsToRepair[i] = ADFField;
        }
    }

    PtrList<const scalarIOList> ADFFields(fieldsToRepair.size());

    fileName tablePath = args.path();

    forAll(fieldsToRepair, kk)
    {

        Info << "reading " << fieldsToRepair[kk] << endl;
        ADFFields.set
        (
            kk,
            new scalarIOList
            (
                IOobject
                (
                    fieldsToRepair[kk],
                    runTime.constant(),
                    runTime,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            )
        );
    }

    PtrList<scalarIOList> repairedADFFields(fieldsToRepair.size());
    forAll(fieldsToRepair, kk)
    {
        repairedADFFields.set
        (
            kk,
            new scalarIOList
            (
                IOobject
                (
                    "repaired"+fieldsToRepair[kk],
                    runTime.constant(),
                    runTime,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                ADFFields[kk]
            )
        );

        Info << "created field " << repairedADFFields[kk].name() << endl;
    }


    PtrList<const scalarIOList> PSRFields(PSRFieldNames.size());

    forAll(PSRFieldNames, kk)
    {

        Info << "reading " << PSRFieldNames[kk] << endl;
        PSRFields.set
        (
            kk,
            new scalarIOList
            (
                IOobject
                (
                    PSRFieldNames[kk],
                    runTimePSR.constant(),
                    runTimePSR,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            )
        );
    }


    if(!extendTable)
    {
        #include "repairADFFields.H"
    }
    else
    {
        #include "extendADFFields.H"
    }


    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
