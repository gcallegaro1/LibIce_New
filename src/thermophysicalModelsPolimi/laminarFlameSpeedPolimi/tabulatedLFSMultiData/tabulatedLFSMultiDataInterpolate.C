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

\*---------------------------------------------------------------------------*/

#include "tabulatedLFSMultiData.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * * * //

void tabulatedLFSMultiData::getTabDataToReadNamesDims
(
    const dictionary& tableSubDict,             //- Sub-dictionary including the tabData list to read, e.g. "Hydrogen{}"
    const wordList& availTabDataNames,          //- List of available tabulated fields names (the "fields" inside tableProperties) 
    const word& tabDataToReadList,              //- Name of the list to read, e.g.: "tabDataToRead"
    DynamicList<word>& tabDataNames,            //- List of names of tabulated fields to read
    PtrList<dimensionSet>& tabDataDims,         //- List of dimensions of tabulated fields to read
    const bool& debug
)
{
    // * * * * Read names and dimensions of tabulated data that the user desires to read * * * * //

    //- Reset dynamic lists to 0 elements
    tabDataNames.clear();
    tabDataDims.setSize(0);

    //- Append, if present, ordered list of current mesh type, identified with its "tabDataToReadList"
    if (tableSubDict.found(tabDataToReadList))
    {  
        //---> Read the list of field names and dimensions specified by the user, checking if available
        //     inside the table.

        ITstream& is = tableSubDict.lookup(tabDataToReadList);

        is.readBegin("List");

        while (true)
        {
            token t(is);

            if (t.isPunctuation() && t.pToken() == token::END_LIST)
            {
                //- Add the token removed by definition token t(is)
                is.putBack(t);
                break;
            }

            if (!t.isPunctuation() || t.pToken() != token::BEGIN_LIST)
            {
                FatalErrorInFunction
                    << "Expected a tuple (starting with '('), but found: " << t.info()
                    << " in table '" << tableName_ << "'" << exit(FatalError);
            }

            //- Add the token removed by definition token t(is)
            is.putBack(t);

            //- Read the tuple (name [dims])
            is.readBegin("List");

            word name(is);
            dimensionSet dims(is);

            is.readEnd("List");

            if (findIndex(availTabDataNames, name) == -1)
            {
                FatalErrorInFunction
                    << "The field '" << name << "' is not available inside table '" << tableName_
                    << "'" << nl
                    << "---> Please choose among the following list of tabulated fields: " 
                    << availTabDataNames << exit(FatalError);
            }

            tabDataNames.append(name);
            tabDataDims.setSize(tabDataDims.size() + 1);
            tabDataDims.set(tabDataDims.size() - 1, new dimensionSet(dims));
        }

        is.readEnd("List");

        Info << "Fine lettura tabella: " << tabDataToReadList << nl
            << "tabDataNames = " << tabDataNames << nl
            << "tabDataDims = " << tabDataDims << endl;


        /*
        //- Old code version which does not compile

        //List< Tuple2< word, dimensionSet > > userDataToRead(tableSubDict.lookup< List< Tuple2< word, dimensionSet > > >(tabDataToReadList));

        forAll(userDataToRead, fieldI)
        {
            word tabDataNamesI = userDataToRead[fieldI].first();        
            dimensionSet tabDataDimsI = userDataToRead[fieldI].second();
            
            //- Check if user entry is consistent with available tabulated data
            forAll(availTabDataNames, nameI)
            {
                word availFieldI = availTabDataNames[nameI];

                if(tabDataNamesI == availFieldI)
                {
                    if(debug)
                    {
                        Info<< "---> From LFS table the field '" << tabDataNamesI 
                            << "' with dimensions = " << tabDataDimsI
                            << " will be read." << endl;
                    }

                    break;
                }
                else
                {
                    if(nameI == (availTabDataNames.size()-1))
                    {
                        FatalErrorIn("tabulatedLFSMultiDataInterpolate.C")
                            << "In reading '" << tabDataToReadList << "' entry list:" << nl
                            << "---> The '" << tabDataNamesI 
                            << "' is not available inside table '" << tableName_
                            << "'" << nl
                            << "---> Please choose among the following list of tabulated fields: " 
                            << availTabDataNames
                            << exit(FatalError);
                    }
                }
            }
            
            //- Append to tabDataNames DynamicList
            tabDataNames.append(tabDataNamesI);

            //- Append to tabDataDims PtrList
            label currTabDataDimsSize = tabDataDims.size();
            tabDataDims.setSize(currTabDataDimsSize + 1);
            tabDataDims.set(currTabDataDimsSize, new dimensionSet(tabDataDimsI));
        }
        */
    }
    else
    {
        /* Handle legacy case with only Su and deltaL0 by default */

        //- Set tabDataDims size
        tabDataDims.setSize(2);

        //- Add 'laminarFlameSpeedTable' field for laminar flame speed [m/s]
        tabDataNames.append("laminarFlameSpeedTable");
        tabDataDims.set(0, new dimensionSet(1, -1, 0, 0, 0, 0, 0));

        //- Add 'deltaLTable' field for laminar flame thickness [m]
        tabDataNames.append("deltaLTable");
        tabDataDims.set(1, new dimensionSet(1, 0, 0, 0, 0, 0, 0));
    }
    
    return;
}


label tabulatedLFSMultiData::getTabDataIndex
(
    const word& tabDataName
) const
{
    label tabDataNameLabel = -1;

    forAll(tabDataNames_, fieldI)
    {
        word tabDataNamesI = tabDataNames_[fieldI];

        if(tabDataNamesI == tabDataName)
        {
            if(tabData_[fieldI]().name() == tabDataName)
            {
                //- Found tabData index
                tabDataNameLabel = fieldI;
                break;
            }
            else
            {
                FatalErrorIn("tabulatedLFSMultiDataInterpolate.C")
                    << "Name list of tabulated data 'tabDataNames_' not consistent with 'tabData_' list." << nl 
                    << "Indeed, the name '" << tabDataName 
                    << "' has index " << fieldI << " in 'tabDataNames' (" << tabDataNamesI 
                    << ") while the same index gives the field '" << tabData_[fieldI]().name() 
                    << "' in 'tabData_' list." << nl
                    << "---> Please check the implementation!" 
                    << exit(FatalError);
            }
        }
        else
        {
            if(fieldI == (tabDataNames_.size()-1))
            {
                FatalErrorIn("tabulatedLFSMultiDataInterpolate.C")
                    << "The field '" << tabDataName << "' is not available inside 'tabDataNames_' list: " 
                    << tabDataNames_ << nl
                    << "---> Please tabulate it or assign it without this table!" 
                    << exit(FatalError);
            }
        }
    }

    return tabDataNameLabel;
}


scalar tabulatedLFSMultiData::tabDataPTPhi
(
    const autoPtr<scalarIOList>& tabData,
    const word& tabDataName,
    scalar p,
    scalar Tu,
    scalar phi,
    scalar Yres
) const
{

    scalar eqvi = min(max(phi, eqvMin_), eqvMax_);
    scalar Tui = min(max(Tu, TMin_), TMax_);
    scalar pi = min(max(p, pMin_), pMax_);

    label ipPrev, ipNext;
    getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

    label ieqvPrev, ieqvNext;
    getClosestIndexes(ieqvPrev, ieqvNext, eqvi, eqvInterval_, eqvMin_, eqvMax_);

    label ituPrev, ituNext;
    getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);


    scalar tabDataInterp = multiLinearInterpolation
    (
        ieqvPrev,
        ieqvNext,
        ituPrev,
        ituNext,
        ipPrev,
        ipNext,
        pi,
        Tui,
        eqvi,
        tabData()
    );
    
    if(tabDataName == "laminarFlameSpeedTable")
    {
        //- Apply residual gases influence, if
        //  tabData is Su0 (laminar flame speed)
        tabDataInterp *= (1.0 - f_*Yres);
    }

    return tabDataInterp;
}


tmp<volScalarField> tabulatedLFSMultiData::tabDataPTPhi
(
    const autoPtr<scalarIOList>& tabData,
    const word& tabDataName,
    const dimensionSet& tabDataDim,
    const volScalarField& p,
    const volScalarField& Tu,
    const volScalarField& phi,
    const volScalarField& egr
) const
{
    //- Handle specific fields names (legacy)
    word tempTabDataName = tabDataName;

    if(tabDataName == "laminarFlameSpeedTable")
    {
        tempTabDataName = "Su0";
    }

    //- Create temporary field of the tabulated data to extract
    //  as multi-linear interpolation

    tmp<volScalarField> tempTabDataInterp
    (
        new volScalarField
        (
            IOobject
            (
                tempTabDataName,
                p.time().timeName(),
                p.db(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            p.mesh(),
            dimensionedScalar(tempTabDataName, tabDataDim, 0.0)
        )
    );

    volScalarField& tabDataInterp = tempTabDataInterp.ref();

    forAll(tabDataInterp, celli)
    {
        tabDataInterp[celli] = tabDataPTPhi(tabData, tabDataName, p[celli], Tu[celli], phi[celli], egr[celli]);
    }

    volScalarField::Boundary& bTabDataInterp =  tabDataInterp.boundaryFieldRef();

    forAll(tabDataInterp.boundaryField(), patchi)
    {
        forAll(tabDataInterp.boundaryField()[patchi], facei)
        {
            bTabDataInterp[patchi][facei] =
                tabDataPTPhi
                (
                    tabData,
                    tabDataName,
                    p.boundaryField()[patchi][facei],
                    Tu.boundaryField()[patchi][facei],
                    phi.boundaryField()[patchi][facei],
                    egr.boundaryField()[patchi][facei]
                );
        }
    }

    return tempTabDataInterp;
}

// **************************************** //

scalar tabulatedLFSMultiData::multiLinearInterpolation
(
    label ieqvPrev,
    label ieqvNext,
    label itPrev,
    label itNext,
    label ipPrev,
    label ipNext,
    scalar p,
    scalar T,
    scalar eqv,
    const scalarIOList& dataField
) const
{

    scalarField queryPoint(nDimensions_, 0);

    queryPoint[pressure] = p;
    queryPoint[mixtureFraction] = eqv;
    queryPoint[temperature] = T;

    #include "getDefinedLFSIndexes.H"

    if(tableIndexesSize == 1)
    {
        // compute index and return exact point location
        label curIndexInTable = getTableFullIndex(ipPrev, itPrev, ieqvPrev);

        scalar interpolatedData = dataField[curIndexInTable];

        return interpolatedData;
    }

    #include "calcDefinedLFSWeights.H"

    scalarField weights(tableIndexes.size(), 1);

    scalar interpolatedValue(0.0);

    forAll(weights, i)
    {
        forAll(activeCoord, j)
        {

            activeCoord[j]?
            weights[i] *= mag(queryPoint[j] - dataIntervals_[j][oppositeIndexes[i][j]])
            :
            weights[i] *= 1.0
            ;
        }

        label curTableIndex = getTableFullIndex
                                            (
                                                tableIndexes[i][pressure],
                                                tableIndexes[i][temperature],
                                                tableIndexes[i][mixtureFraction]
                                            );

        interpolatedValue +=
                                        weights[i]
                                        *
                                        dataField[curTableIndex];

    }

    return interpolatedValue/totalVolume;

}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
