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

    IFstream controlFile(args.path()/"decomposeTableDict");
    dictionary decomposeTableDict(controlFile);

    label nSubDomains = readLabel(decomposeTableDict.lookup("numberOfSubDomains"));

    label nPressureLevels = readLabel(decomposeTableDict.lookup("nPressureLevels"));
    label nTemperatureLevels = readLabel(decomposeTableDict.lookup("nTemperatureLevels"));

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

    IFstream tablePropFile(args.path()/".."/tableNames[0]/"tableProperties");
    dictionary tableProp(tablePropFile);

    wordList outputSpecies(tableProp.lookup("outputSpecies"));

    Switch includeNOx(decomposeTableDict.lookup("includeNOx"));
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

    PtrList<scalarIOList> reconstructedFields(fieldsToReconstruct.size());

    fileName tablePath = args.path();

    forAll(reconstructedFields, kk)
    {

        reconstructedFields.set
        (
            kk,
            new scalarIOList
            (
                IOobject
                (
                    fieldsToReconstruct[kk],
                    runTime.constant(),
                    runTime,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                scalarField(0)
            )
        );

    }

    Switch decomposeP(decomposeTableDict.lookup("decomposeP"));
    Switch decomposeT(decomposeTableDict.lookup("decomposeT"));
    Switch decomposeZ(decomposeTableDict.lookup("decomposeZ"));

    scalarField pValues(0);
    scalarField tValues(0);
    scalarField zValues(0);

    scalarField z2Values(0);
    scalarField c2Values(0);

    if(decomposeP)
    {
        forAll(tableNames, i)
        {
            IFstream tablePropFile(args.path()/".."/tableNames[i]/"tableProperties");
            dictionary tableProp(tablePropFile);
            scalarField curpValues = scalarField(tableProp.lookup("pValues"));
            if(pValues.size() < 1)
            {
                pValues.setSize(curpValues.size());
                forAll(pValues, pi)
                {
                    pValues[pi] = curpValues[pi];
                }
            }
            else
            {
                boolList foundP(curpValues.size(), false);
                forAll(curpValues, cpi)
                {

                    forAll(pValues, pi)
                    {
                        if(pValues[pi] == curpValues[cpi])
                        {
                            foundP[cpi] = true;
                        }
                    }
                }
                forAll(curpValues, cpi)
                {
                    if(!foundP[cpi])
                    {
                        label curSize = pValues.size();
                        pValues.setSize(curSize+1);
                        pValues[curSize] = curpValues[cpi];
                    }
                }


            }

        }

        Info << "PARALLEL pValues = " << pValues << endl;

    }
    else
    {

        IFstream tablePropFile(args.path()/".."/tableNames[0]/"tableProperties");
        dictionary tableProp(tablePropFile);
        pValues = scalarField(tableProp.lookup("pValues"));

        Info << "SERIAL pValues = " << pValues << endl;

    }

    if(decomposeT)
    {
        forAll(tableNames, i)
        {
            IFstream tablePropFile(args.path()/".."/tableNames[i]/"tableProperties");
            dictionary tableProp(tablePropFile);
            scalarField curtValues = scalarField(tableProp.lookup("tValues"));
            if(tValues.size() < 1)
            {
                tValues.setSize(curtValues.size());
                forAll(tValues, ti)
                {
                    tValues[ti] = curtValues[ti];
                }
            }
            else
            {
                boolList foundT(curtValues.size(), false);
                forAll(curtValues, cti)
                {

                    forAll(tValues, ti)
                    {
                        if(tValues[ti] == curtValues[cti])
                        {
                            foundT[cti] = true;
                        }
                    }
                }
                forAll(curtValues, cti)
                {
                    if(!foundT[cti])
                    {
                        label curSize = tValues.size();
                        tValues.setSize(curSize+1);
                        tValues[curSize] = curtValues[cti];
                    }
                }


            }

        }

        Info << "PARALLEL tValues = " << tValues << endl;

    }
    else
    {

        IFstream tablePropFile(args.path()/".."/tableNames[0]/"tableProperties");
        dictionary tableProp(tablePropFile);
        tValues = scalarField(tableProp.lookup("tValues"));

        Info << "SERIAL tValues = " << tValues << endl;

    }


    {

        IFstream tablePropFile(args.path()/".."/tableNames[0]/"tableProperties");
        dictionary tableProp(tablePropFile);
        zValues = scalarField(tableProp.lookup("zValues"));

        Info << "SERIAL zValues = " << zValues << endl;

    }



    PtrList<scalarField> localpValues(nPressureLevels);
    PtrList<scalarField> localtValues(nTemperatureLevels);

    {

        label pSize = pValues.size();
        label tSize = tValues.size();

        label pValuesInSubDomains = pSize / nPressureLevels;
        label tValuesInSubDomains = tSize / nTemperatureLevels;

        label curPSize = 0;
        label curTSize = 0;
        label curPIndex = 0;
        label curTIndex = 0;

        for(label pi = 0; pi < nPressureLevels; pi++)
        {
            localpValues.set
            (
                pi,
                new scalarField(pValuesInSubDomains)
            );

            curPSize += pValuesInSubDomains;

        }

        for(label pi = 0; pi < pValues.size()-curPSize; pi++)
        {
            label curSize = localpValues[pi].size();
            localpValues[pi].setSize(curSize+1);
        }

        for(label pi = 0; pi < nPressureLevels; pi++)
        {
            forAll(localpValues[pi], ipp)
            {
                localpValues[pi][ipp] = pValues[curPIndex];
                curPIndex++;
            }

        }

        Info << "pValues = " << pValues << endl;
        Info << "localpValues = " << localpValues << endl;


        for(label ti = 0; ti < nTemperatureLevels; ti++)
        {
            localtValues.set
            (
                ti,
                new scalarField(tValuesInSubDomains)
            );

            curTSize += tValuesInSubDomains;

        }

        for(label ti = 0; ti < tValues.size()-curTSize; ti++)
        {
            label curSize = localtValues[ti].size();
            localtValues[ti].setSize(curSize+1);
        }


        for(label ti = 0; ti < nTemperatureLevels; ti++)
        {
            forAll(localtValues[ti], itt)
            {
                localtValues[ti][itt] = tValues[curTIndex];
                curTIndex++;
            }

        }

        Info << "tValues = " << tValues << endl;
        Info << "localtValues = " << localtValues << endl;



    }


    scalarField cValues((tableProp.lookup("cValues")));

    scalarField ChiValues(1,0);

    if(ADF)
    {
        ChiValues = scalarField(tableProp.lookup("ChiInterval"));
    }

    c2Values = scalarField(tableProp.lookup("c2Values"));
    z2Values = scalarField(tableProp.lookup("z2Values"));
    Switch assumeMixingLine(tableProp.lookup("assumeMixingLine"));
    Switch rhoInPvSource(tableProp.lookup("rhoInPvSource"));
    Switch includeFuelEvaporation(tableProp.lookup("includeFuelEvaporation"));
    scalar TFuelMixingLine(readScalar(tableProp.lookup("TFuelMixingLine")));
    scalar Zstoich(readScalar(tableProp.lookup("stoichiometricMixtureFraction")));
    scalarField outputSpeciesW((tableProp.lookup("outputSpeciesW")));

    Info << "cValues are = " << cValues << endl;

    label totalSize = 1;

    {
        #include "reconstructADF.H"
    }

    {

        Info << "Writing tableProperties dictionary" << endl;

        IOdictionary tableProperties
        (
            IOobject
            (
                "tableProperties",
                tablePath,
                runTime,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE,
                false

            )
        );

        tableProperties.add("stoichiometricMixtureFraction", Zstoich);
        tableProperties.add("assumeMixingLine", assumeMixingLine);
        tableProperties.add("rhoInPvSource", rhoInPvSource);
        tableProperties.add("includeFuelEvaporation", includeFuelEvaporation);
        tableProperties.add("TFuelMixingLine", TFuelMixingLine);
        tableProperties.add("cValues", cValues);
        if(ADF)
        {
            tableProperties.add("ChiInterval", ChiValues);
        }
        tableProperties.add("c2Values", c2Values);
        tableProperties.add("z2Values", z2Values);
        tableProperties.add("zValues", zValues);
        tableProperties.add("tValues", tValues);
        tableProperties.add("pValues", pValues);
        tableProperties.add("outputSpecies", outputSpecies);
        tableProperties.add("outputSpeciesW", outputSpeciesW);

        if(includeNOx)
        {
            tableProperties.add("NOxValues", NOxValues);
            tableProperties.add("ZMinForNOx", ZMinForNOx);
            tableProperties.add("ZMaxForNOx", ZMaxForNOx);
        }

        OFstream dataStream(tablePath/"tableProperties");
        tableProperties.writeData(dataStream);

    }


    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
