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

#include "tabulatedEGRLFSMultiData.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(tabulatedEGRLFSMultiData, 0);

addToRunTimeSelectionTable
(
    laminarFlameSpeed,
    tabulatedEGRLFSMultiData,
    dictionary
);

const label tabulatedEGRLFSMultiData::nDimensions_(4);


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

tabulatedEGRLFSMultiData::tabulatedEGRLFSMultiData
(
    const dictionary& dict,
    const volScalarField& Tu,
    const volScalarField& p,
    const volScalarField& Z  
)
:
    laminarFlameSpeed(dict, Tu, p, Z),

    coeffsDict_(dict.subDict(typeName + "Coeffs").subDict(fuel_)),

    masterDir_(fileName(coeffsDict_.lookup("masterDir")).expand()),
    tableName_(coeffsDict_.lookup("tableName")),
    LFSlibraryPath_(fileName(masterDir_/tableName_)),
    LFSTableName_(tableName_),
    LFSTime_
    (
        Time::controlDictName,
        masterDir_,
        LFSTableName_
    ),

    settingsFile_(LFSlibraryPath_/"tableProperties"),
    settingsDict_(settingsFile_),

    eqvInterval_(settingsDict_.lookup("eqvrValues")),
    tInterval_(settingsDict_.lookup("tValues")),
    pInterval_(settingsDict_.lookup("pValues")),
    egrInterval_(settingsDict_.lookup("egrValues")),

    pMinForLibrary_(min(pInterval_)),
    pMaxForLibrary_(max(pInterval_)),

    tMinForLibrary_(min(tInterval_)),
    tMaxForLibrary_(max(tInterval_)),

    eqvMinForLibrary_(min(eqvInterval_)),
    eqvMaxForLibrary_(max(eqvInterval_)),
    
    egrMinForLibrary_(min(egrInterval_)),
    egrMaxForLibrary_(max(egrInterval_)),

    nEqvIntervals_(eqvInterval_.size()),
    nTIntervals_(tInterval_.size()),
    nPIntervals_(pInterval_.size()),
    nEGRIntervals_(egrInterval_.size()),

    eqvMin_(min(eqvInterval_)),
    eqvMax_(max(eqvInterval_)),

    TMin_(min(tInterval_)),
    TMax_(max(tInterval_)),

    pMin_(min(pInterval_)),
    pMax_(max(pInterval_)),
    
    EGRMin_(min(egrInterval_)),
    EGRMax_(max(egrInterval_)),

    dataIntervals_(4),

    uniformEqvr_(false),
    uniformEqvrValue_(1.0),
    
    alphaSt_(settingsDict_.lookupOrDefault<scalar>("alphaSt", 0.0)),
    egrFieldName_(dict.lookupOrDefault<word>("egrFieldNameForLFS", "actualEGR")),
    
    egrStarPtr_
    (
        new volScalarField
        (
            IOobject
            (
                typeName + "::egrStar",
                p_.time().timeName(),
                p_.db(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            p_.mesh(),
            dimensionedScalar("zero", dimless, 0.0)
        )
    ),

    availTabDataNames_
    (
        settingsDict_.lookupOrDefault<wordList>
        (
            "fields", 
            wordList
            (
                IStringStream
                (   
                    "( laminarFlameSpeedTable deltaLTable )"
                )()
            )
        )
    ),                    

    tabDataToReadListName_("tabDataToRead"),
    tabDataNames_(0),
    tabDataDims_(0),
    tabData_(0)

{  
    //- Set names and dimensions of tabulated data that the user desires to read
    getTabDataToReadNamesDims
    (
        coeffsDict_,
        availTabDataNames_,
        tabDataToReadListName_,
        tabDataNames_,
        tabDataDims_
    );

    //- Set the tabData list according to tabDataNames
    forAll (tabDataNames_, fieldI)
    {
        tabData_.append
        (
            autoPtr<scalarIOList>
            (
                new scalarIOList
                (
                    IOobject
                    (
                        tabDataNames_[fieldI],
                        LFSTime_.constant(),
                        LFSTime_,
                        IOobject::MUST_READ,
                        IOobject::NO_WRITE
                    )
                )
            )   
        );
    }

    Info << "From laminar flame speed table '" << tableName_ << "' the following data are read:" << endl;
    Info << "-> (";   
    forAll(tabData_, dataI)
    {
        Info << tabData_[dataI]().name();
        
        if(dataI == (tabData_.size()-1))
        {
            //- Last item
            Info << ")" << endl;
        }
        else
        {   
            Info << " ";
        }
    } 

    if(coeffsDict_.found("uniformEqvr"))
    {
        uniformEqvr_ = Switch(coeffsDict_.lookup("uniformEqvr"));
        uniformEqvrValue_ = readScalar(coeffsDict_.lookup("uniformEqvrValue"));
    }

    dataIntervals_.set(0, eqvInterval_);
    dataIntervals_.set(1, tInterval_);
    dataIntervals_.set(2, pInterval_);
    dataIntervals_.set(3, egrInterval_);

}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

tabulatedEGRLFSMultiData::~tabulatedEGRLFSMultiData()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

tmp<volScalarField> tabulatedEGRLFSMultiData::operator()() const
{
    word LFSName = "laminarFlameSpeedTable";

    return getFromTable(LFSName);
}


tmp<volScalarField> tabulatedEGRLFSMultiData::deltaL() const
{
    word deltaLName = "deltaLTable";

    return getFromTable(deltaLName);
}

tmp<volScalarField> tabulatedEGRLFSMultiData::alphaStoich() const
{

    tmp<volScalarField> tAlphaStoich
    (
        new volScalarField
        (
            IOobject
            (
                "alphaStoich",
                p_.time().timeName(),
                p_.db(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            p_.mesh(),
            dimensionedScalar("alphaStoich", dimless, alphaSt_)
        )
    );


    return tAlphaStoich;
}

tmp<volScalarField> tabulatedEGRLFSMultiData::getFromTable
(
    const word& tabDataName
)  const
{

    //- The laminar flame speed is calculated only using the actual equivalence ratio (Eqvr),
    //  because if we have EGR with O2 the Phi (equivalence ratio user-specified) changes.

    const volScalarField& phi =
        const_cast<volScalarField&>
        (p_.mesh().lookupObject<volScalarField>("Eqvr"));

    bool verboseEGR = false;

    if(tabDataName == "laminarFlameSpeedTable")
    {
        scalar maxPhi = max(phi).value();
        scalar minPhi = min(phi).value();
        reduce(maxPhi, maxOp<scalar>());
        reduce(minPhi, minOp<scalar>());
        Info << "max Phi = " << maxPhi << ", min Phi = " << minPhi << endl;

        verboseEGR = true;
    }

    //- Calculate the EGR field value according to table definition (*egrStarPtr_)    
    calcEGRForTable(phi, verboseEGR);    
    const volScalarField& egr = *egrStarPtr_;

    //- Retrieve tabData from tabDataName
    label tabDataLabel = getTabDataIndex(tabDataName);
    
    return tabDataPTPhi
    (
        tabData_[tabDataLabel],
        tabDataName,
        tabDataDims_[tabDataLabel],
        p_,
        Tu(),
        phi,
        egr
    );
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
