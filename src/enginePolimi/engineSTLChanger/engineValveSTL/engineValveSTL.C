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

#include "engineValveSTL.H"
#include "interpolateXY.H"
#include "IFstream.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    //- Engine valve type names
    template<> 
    const char* Foam::NamedEnum
    <
        Foam::engineValveSTL::engineValveType, 
        6
    >::names[] =
    {
        "generic",
        "intake",
        "exhaust",
        "injector",
        "intakeCrossover",
        "exhaustCrossover"
    };

    //- Engine valve type name
    const NamedEnum<engineValveSTL::engineValveType, 6> 
        engineValveSTL::engineValveTypeName_;
}

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //

typename Foam::engineValveSTL::engineValveType
Foam::engineValveSTL::wordToEngineValveType(const word& type)
{
    engineValveType valveType = evGENERIC;

    if (type == engineValveTypeName_[evGENERIC])
    {
        valveType = evGENERIC;
    }
    else if (type == engineValveTypeName_[evINTAKE])
    {
        valveType = evINTAKE;
    }
    else if (type == engineValveTypeName_[evEXHAUST])
    {
        valveType = evEXHAUST;
    }
    else if (type == engineValveTypeName_[evINJECTOR])
    {
        valveType = evINJECTOR;
    }
    else if (type == engineValveTypeName_[evINTAKE_CROSSOVER])
    {
        valveType = evINTAKE_CROSSOVER;
    }
    else if (type == engineValveTypeName_[evEXHAUST_CROSSOVER])
    {
        valveType = evEXHAUST_CROSSOVER;
    }
    else
    {
        FatalErrorInFunction
            << "Invalid engineValveType " << type
            << ".  Valid types are:" << engineValveTypeName_.words()
            << exit(FatalError);
    }

    return valveType;
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::engineValveSTL::lift
(
    const scalar& crankAngle
)
{
    //- Handle out-of-bound (0,cycleDuration_) crankAngles
    label curCycle = crankAngle/cycleDuration_;
    scalar curTheta = crankAngle - curCycle * cycleDuration_;

    //- Extract value from valve lift profile
    return interpolateXY
    (
        curTheta,
        liftProfile_.x(),
        liftProfile_.y()
    );
}


void Foam::engineValveSTL::calcCoordinateSystemOrigin()
{
    //TO BE IMPLEMENTED
}


void Foam::engineValveSTL::calcCoordinateRotationE3()
{
    //TO BE IMPLEMENTED
}


void Foam::engineValveSTL::calcValveToSeatDistance()
{
    //TO BE IMPLEMENTED
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::engineValveSTL::engineValveSTL
(
    const word& name,
    const scalar& cycleDuration,
    const dictionary& valveDict,
    const fileName& constantFolderPath
)
:
    name_(name),
    valveDict_(valveDict),
    type_
    (
        wordToEngineValveType(valveDict.lookup("type"))
    ),
    typeName_(engineValveTypeName_[type_]),
    cylNumb_(valveDict.lookupOrDefault<label>("cylNumb",0)),
    coordinateSystemType_(valveDict.lookupOrDefault<word>("coordinateSystemType", "cartesian")),
    coordinateSystemOrigin_(valveDict.lookupOrDefault<vector>("coordinateSystemOrigin", vector::zero)),
    coordinateRotationType_(valveDict.lookupOrDefault<word>("coordinateRotationType", "cylindrical")),
    coordinateRotationE3_(valveDict.lookupOrDefault<vector>("coordinateRotationE3", vector::zero)),
    liftProfile_
    (
        "theta",
        "lift",
        name_,
        IFstream
        (
            constantFolderPath/string(valveDict.lookup("liftProfileFile"))
        )()
    ),
    minLift_(readScalar(valveDict.lookup("minLift"))),
    valveToSeatDistance_(valveDict.lookupOrDefault<scalar>("valveToSeatDistance", minLift_)),
    closingInterferenceVal_(valveDict.lookupOrDefault<scalar>("closingInterferenceVal", 1e-4)),
    cycleDuration_(cycleDuration),
    stemSTLPatchName_(valveDict.lookupOrDefault<word>("stemPatch", name_+"Stem")),
    bottomSTLPatchName_(valveDict.lookupOrDefault<word>("bottomPatch", name_+"Bottom")),
    diagonalSTLPatchName_(valveDict.lookupOrDefault<word>("diagonalPatch", name_+"Diagonal")),
    seatDiagonalSTLPatchName_(valveDict.lookupOrDefault<word>("seatDiagonalPatch", name_+"SeatDiagonal")),
    topSTLPatchName_(valveDict.lookupOrDefault<word>("topPatch", name_+"Top")),
    sideSTLPatchName_(valveDict.lookupOrDefault<word>("sidePatch", name_+"Side")),
    
    valveSTLPatchesToMove_
    (
        valveDict.lookupOrDefault<wordList>
        (
            "valveSTLPatchesToMove", 
            wordList(4, word::null)
        )
    ),
    
    readCylNumb_(valveDict.found("cylNumb")),
    readCoordinateSystemType_(valveDict.found("coordinateSystemType")),
    readCoordinateSystemOrigin_(valveDict.found("coordinateSystemOrigin")),
    readCoordinateRotationType_(valveDict.found("coordinateRotationType")),
    readCoordinateRotationE3_(valveDict.found("coordinateRotationE3")),
    readValveToSeatDistance_(valveDict.found("valveToSeatDistance")),
    readClosingInterferenceVal_(valveDict.found("closingInterferenceVal")),
    readStemSTLPatchName_(valveDict.found("stemPatch")),
    readBottomSTLPatchName_(valveDict.found("bottomPatch")),
    readDiagonalSTLPatchName_(valveDict.found("diagonalPatch")),
    readSeatDiagonalSTLPatchName_(valveDict.found("seatDiagonalPatch")),
    readTopSTLPatchName_(valveDict.found("topPatch")),
    readSideSTLPatchName_(valveDict.found("sidePatch")),
    readValveSTLPatchesToMove_(valveDict.found("valveSTLPatchesToMove"))
{
    Info << nl << "---> engineValveSTL called " << name_ << " features:" << endl;
    
    Info << "type = " << typeName_ << endl;
    Info << "cylNumb = " << cylNumb_ << endl;
    Info << "minLift = " << minLift_*1e3 << " [mm]" << endl;
    Info << "liftProfileFile = " << valveDict_.lookup("liftProfileFile") << endl;
    
    //- ADD check lift profile defined over all engine cycle duration
    //  and rise error if not
    
    //- ADD calc maximum lift
    
    //- ADD valve opening THEORICAL duration calculation
    //  -) calculate opening and closing instants at SMALL value
    //  -) order them
    //  -) calculate opening theorical duration
    
    //- ADD valve opening ACTUAL duration calculation
    //  -) calculate opening and closing instants at minLift
    //  -) order them
    //  -) calculate opening actual duration

    
    if(readCoordinateSystemType_)
    {
        Info << "USER-DEFINED coordinateSystemType = " << coordinateSystemType_ << endl;
    }
    
    if(readCoordinateSystemOrigin_)
    {
        Info << "USER-DEFINED coordinateSystemOrigin = " << coordinateSystemOrigin_ << endl;
    }
    else
    {
        calcCoordinateSystemOrigin(); //YET TO BE IMPLEMENTED
    }
    
    if(readCoordinateRotationType_)
    {
        Info << "USER-DEFINED coordinateRotationType = " << coordinateRotationType_ << endl;
    }
    
    if(readCoordinateRotationE3_)
    {
        Info << "USER-DEFINED coordinateRotationE3 = " << coordinateRotationE3_ << endl;
    }
    else
    {
        calcCoordinateRotationE3(); //YET TO BE IMPLEMENTED
    }
    
    if(readValveToSeatDistance_)
    {
        Info << "USER-DEFINED valveToSeatDistance = " << valveToSeatDistance_*1e-3 << " [mm]" << endl;
    }
    else
    {
        if
        (
            type_ == evGENERIC
        )
        {
            Info << "No need to calculate valve-to-seat distance, as the type is '" << typeName_ << "'" << endl;
        }
        else
        {
            calcValveToSeatDistance(); //YET TO BE IMPLEMENTED
        }
    }
    
    if(readClosingInterferenceVal_)
    {
        Info << "USER-DEFINED closingInterferenceVal = " << closingInterferenceVal_*1e3 << " [mm]" << endl;
    }
    
    if(readStemSTLPatchName_)
    {
        Info << "USER-DEFINED stemPatch = " << stemSTLPatchName_ << endl;
    }
    
    if(readBottomSTLPatchName_)
    {
        Info << "USER-DEFINED bottomPatch = " << bottomSTLPatchName_ << endl;
    }
    
    if(readDiagonalSTLPatchName_)
    {
        Info << "USER-DEFINED diagonalPatch = " << diagonalSTLPatchName_ << endl;
    }
    
    if(readSeatDiagonalSTLPatchName_)
    {
        Info << "USER-DEFINED seatDiagonalPatch = " << seatDiagonalSTLPatchName_ << endl;
    }
    
    if(readTopSTLPatchName_)
    {
        Info << "USER-DEFINED topPatch = " << topSTLPatchName_ << endl;
    }
    
    if(readSideSTLPatchName_)
    {
        Info << "USER-DEFINED sidePatch = " << sideSTLPatchName_ << endl;
    }
    
    if(readValveSTLPatchesToMove_)
    {
        Info << "USER-DEFINED valveSTLPatchesToMove = " << valveSTLPatchesToMove_ << endl;
    }
    else
    {
        //- Assign default names to valveSTLPatchesToMove_ wordList
        valveSTLPatchesToMove_[0] = bottomSTLPatchName_;
        valveSTLPatchesToMove_[1] = sideSTLPatchName_;
        valveSTLPatchesToMove_[2] = diagonalSTLPatchName_;
        valveSTLPatchesToMove_[3] = topSTLPatchName_;
    
        Info << "valveSTLPatchesToMove = " << valveSTLPatchesToMove_ << endl;
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::vector Foam::engineValveSTL::relativeDisplacementFromMinLift
(
    const scalar& crankAngle,
    const bool& keepOpen,
    const bool& keepClosed
)
{
    //- Absolute lift extraction, with respect to valve seat
    scalar curLift = lift(crankAngle);
    
    //- Relative displacement calculation,
    //  with respect to minimum lift position
    scalar relDisp = (curLift - minLift_);
    
    //- Initialize displacement vector and check if valve has to be
    //  opened or closed
    vector relDispVector = vector::zero;
    
    /*
    Info << "     Valve " << name_ << ": curLift = " << curLift*1e3
             << " [mm]; relDisp = " << relDisp*1e3 
             << " [mm]; minLift_ - SMALL = " << (minLift_ - SMALL)*1e3 << " [mm]." << endl;
    */
             
    if( relDisp > 0.0 )
    {
        if(keepClosed)
        {
            Info << "     Valve " << name_ << " will be closed despite: " 
                 << "curLift = " << curLift*1e3 << " [mm]; "
                 << "minLift = " << minLift_*1e3 << " [mm]; "
                 << "actualRelDisp = " << relDisp*1e3 << " [mm]." << endl;
                 
            relDispVector = relativeDisplacementToClose();
        }
        else
        {
            Info << "     Valve " << name_ << " will be opened of " << relDisp*1e3
                 << " [mm] with respect to its minimum lift position." << endl;
            
            //  Change of sign because valve axis points outward 
            //  with respect to bottom patch position
            relDisp *= -1.0;
            
            relDispVector = relDisp*coordinateRotationE3_;
        }
    }
    else
    {
        if(keepOpen)
        {
            scalar oldRelDisp = relDisp;
            relDisp = 0.0;
        
            relDispVector = relDisp*coordinateRotationE3_;
        
            Info << "     Valve " << name_ << " will be kept opened at its minLift despite: " 
                 << "curLift = " << curLift*1e3 << " [mm]; "
                 << "minLift = " << minLift_*1e3 << " [mm]; "
                 << "actualRelDisp = " << oldRelDisp*1e3 << " [mm]; "
                 << "imposedRelDisp = " << relDisp*1e3 << " [mm]." << endl;
        }
        else
        {
            relDispVector = relativeDisplacementToClose();
        }
    }
    
    return relDispVector;
}



Foam::vector Foam::engineValveSTL::relativeDisplacementToClose()
{
    //- Relative displacement calculation,
    //  with respect to minimum lift position
    scalar relDisp = (minLift_ + closingInterferenceVal_);
    
    Info << "     Valve " << name_ << " will be moved of " << relDisp*1e3 
         << " [mm] with respect to its minimum lift position, hence closed with an interference of " 
         << closingInterferenceVal_*1e3 << " [mm] with respect to its seat." << endl;
    
    vector relDispVector = relDisp*coordinateRotationE3_;
    
    return relDispVector;
}



Foam::vector Foam::engineValveSTL::absoluteDisplacementToClose()
{
    //- Absolute displacement calculation,
    //  with respect to valve seat position
    scalar absDisp = (valveToSeatDistance_ + closingInterferenceVal_);
    
    Info << "     Valve " << name_ << " will be moved of " << absDisp*1e3 
         << " [mm] with respect to its seat, hence closed with an interference of " 
         << closingInterferenceVal_*1e3 << " [mm] with respect to its seat." << endl;
    
    vector absDispVector = absDisp*coordinateRotationE3_;
    
    return absDispVector;
}



Foam::vector Foam::engineValveSTL::absoluteDisplacementToMinLift()
{
    //- Absolute displacement calculation,
    //  with respect to valve seat position
    scalar absDisp = (valveToSeatDistance_ - minLift_);
    
    Info << "     Valve " << name_ << " will be moved of " << absDisp*1e3 
         << " [mm] with respect to its seat, hence positioned at its minimum lift" << endl;
    
    vector absDispVector = absDisp*coordinateRotationE3_;
    
    return absDispVector;
}



Foam::vector Foam::engineValveSTL::absoluteDisplacement
(
    const scalar& userLift
)
{
    //- Absolute displacement calculation,
    //  with respect to valve seat position
    scalar absDisp = (valveToSeatDistance_ - userLift);
    
    Info << "     Valve " << name_ << " will be moved of " << absDisp*1e3 
         << " [mm] with respect to its seat, hence positioned at " << userLift*1e3
         << " [mm] from its seat" << endl;
         
    vector absDispVector = absDisp*coordinateRotationE3_;
    
    return absDispVector;
}

