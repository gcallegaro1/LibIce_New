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

#include "enginePortSTL.H"
#include "interpolateXY.H"
#include "IFstream.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    //- Piston type names
    template<> 
    const char* Foam::NamedEnum
    <
        Foam::enginePortSTL::enginePortType, 
        5
    >::names[] =
    {
        "linerGeneric",
        "linerStatic",
        "linerPistonMotion",
        "pistonCrevice",
        "cylinderHeadStatic"
    };

    //- Piston type name
    const NamedEnum<enginePortSTL::enginePortType, 5> 
        enginePortSTL::enginePortTypeName_;
}

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //

typename Foam::enginePortSTL::enginePortType
Foam::enginePortSTL::wordToEnginePortType(const word& type)
{
    enginePortType portType = epLINER_GENERIC;

    if (type == enginePortTypeName_[epLINER_GENERIC])
    {
        portType = epLINER_GENERIC;
    }
    else if (type == enginePortTypeName_[epLINER_STATIC])
    {
        portType = epLINER_STATIC;
    }
    else if (type == enginePortTypeName_[epLINER_PISTON_MOTION])
    {
        portType = epLINER_PISTON_MOTION;
    }
    else if (type == enginePortTypeName_[epPISTON_CREVICE])
    {
        portType = epPISTON_CREVICE;
    }
    else if (type == enginePortTypeName_[epCYLHEAD_STATIC])
    {
        portType = epCYLHEAD_STATIC;
    }
    else
    {
        FatalErrorInFunction
            << "Invalid enginePortType " << type
            << ".  Valid types are:" << enginePortTypeName_.words()
            << exit(FatalError);
    }

    return portType;
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::enginePortSTL::relativeDistanceFromTDC
(
    const scalar& crankAngle
)
{
    return runTimePtr_().pistonPosition(crankAngle);
}


void Foam::enginePortSTL::calcThetaAtTDCAndBDC()
{
    Info << "---> Updating crank-angles with piston at TDC and BDC"
            " related to port STL called '" << name_ << "'." << endl;
         
    //- Calculate crank-angle discretization over 1 crank rotation
    label nCASteps = scalar(360)/deltaThetaMin_;
    
    scalar minDisplacement = GREAT;
    scalar maxDisplacement = SMALL;
    
    for(label CAI = 0; CAI < nCASteps; CAI++)
    {
        scalar curAngle = -180 + scalar(CAI) * deltaThetaMin_;

        scalar pistonPos = relativeDistanceFromTDC(curAngle);

        //- Detect crank-angle with piston at TDC
        if(pistonPos < minDisplacement)
        {
            minDisplacement = pistonPos;
            thetaAtMinDisplacement_ = curAngle;
        }
        
        //- Detect crank-angle with piston at BDC
        if(pistonPos > maxDisplacement)
        {
            maxDisplacement = pistonPos;
            thetaAtMaxDisplacement_ = curAngle;
        }
    }
    
    Info << "     TDC crank-anlge = " << thetaAtMinDisplacement_ << " [CAD]" << nl
         << "     BDC crank-anlge = " << thetaAtMaxDisplacement_ << " [CAD]" << endl;
         
    return;
}


void Foam::enginePortSTL::calcCoordinateSystemOrigin()
{
    //TO BE IMPLEMENTED
}


void Foam::enginePortSTL::calcCoordinateRotationE3()
{
    //TO BE IMPLEMENTED
    
    // For now, init as Z axis
    
    coordinateRotationE3_[vector::Z] = 1;
}


Foam::scalar Foam::enginePortSTL::userMotion
(
    const scalar& crankAngle
)
{
    //- Handle out-of-bound (0,cycleDuration_) crankAngles
    label curCycle = crankAngle/cycleDuration_;
    scalar curTheta = crankAngle - curCycle * cycleDuration_;

    //- Extract value from port motion profile
    return interpolateXY
    (
        curTheta,
        portMotionProfile_.x(),
        portMotionProfile_.y()
    );
}


void Foam::enginePortSTL::checkFoundSTLPatchesToMove()
{
    switch (type_)
    {
        case epLINER_STATIC:
        {
            if(readPortSTLPatchesToMove_)
            {
                FatalErrorInFunction
                << "Provided word list 'portSTLPatchesToMove'"
                   " including all STL patches that need to be moved"
                   " when a static port of type '" << typeName_ << "' is selected." << nl
                << "Please REMOVE it from " << portDict_.name() << " dictionary"
                   " or change port type." << nl << nl
                << abort(FatalError);
            }

            break;
        }
        case epCYLHEAD_STATIC:
        {
            if(readPortSTLPatchesToMove_)
            {
                FatalErrorInFunction
                << "Provided word list 'portSTLPatchesToMove'"
                   " including all STL patches that need to be moved"
                   " when a static port of type '" << typeName_ << "' is selected." << nl
                << "Please REMOVE it from " << portDict_.name() << " dictionary"
                   " or change port type." << nl << nl
                << abort(FatalError);
            }

            break;
        }
        default:
        {
            if(readPortSTLPatchesToMove_)
            {
                Info << "USER-DEFINED portSTLPatchesToMove = " << portSTLPatchesToMove_ << endl;
            }
            else
            {
                FatalErrorInFunction
                << "Not provided word list 'portSTLPatchesToMove'"
                   " including all STL patches that need to be moved." << nl
                << "This is mandatory for port of type '" << typeName_ << "'." << nl
                << "Please ADD it to " << portDict_.name() << " dictionary"
                   " or change port type." << nl << nl
                << abort(FatalError);
            }
        }
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::enginePortSTL::enginePortSTL
(
    const word& name,
    const scalar& cycleDuration,
    const dictionary& portDict,    
    const fileName& rootPath,
    const fileName& caseName,
    const fileName& constantName,
    const fileName& globalCaseName,
    const fileName& controlDictName
)
:
    name_(name),
    portDict_(portDict),
    type_
    (
        wordToEnginePortType(portDict.lookup("type"))
    ),
    typeName_(enginePortTypeName_[type_]),
    cylNumb_(portDict.lookupOrDefault<label>("cylNumb",0)),
    runTimePtr_
    (
        engineTime::New //CHECK!!
        (
            controlDictName,
            rootPath,
            caseName,
            globalCaseName
        )
    ),
    cycleDuration_(cycleDuration),
    coordinateSystemType_(portDict.lookupOrDefault<word>("coordinateSystemType", "cartesian")),
    coordinateSystemOrigin_(portDict.lookupOrDefault<vector>("coordinateSystemOrigin", vector::zero)),
    coordinateRotationType_(portDict.lookupOrDefault<word>("coordinateRotationType", "cylindrical")),
    coordinateRotationE3_(portDict.lookupOrDefault<vector>("coordinateRotationE3", vector::zero)),  
    
    portMotionProfile_
    (
        "theta",
        "motion",
        name_,
        IFstream
        (
            rootPath/caseName/constantName/string(portDict.lookupOrDefault<word>
                                                    (
                                                        "motionProfileFile", 
                                                        "(0 0)"
                                                    )
                                                 )
        )()
    ),
      
    portSTLPatchesToMove_
    (
        portDict.lookupOrDefault<wordList>
        (
            "portSTLPatchesToMove", 
            wordList(0)
        )
    ),
    
    portActiveEnginePhases_
    (
        portDict.lookupOrDefault<wordList>
        (
            "portActiveEnginePhases", 
            wordList(0)
        )
    ),
    
    readCylNumb_(portDict.found("cylNumb")),
    meshPortClosed_(portDict.lookupOrDefault<bool>("meshPortClosed", true)),
    useSTLForMesh_(portDict.lookupOrDefault<bool>("useSTLForMesh", true)),
    useSnappyHexMeshForMesh_(portDict.lookupOrDefault<bool>("useSnappyHexMeshForMesh", true)),
    readCoordinateSystemType_(portDict.found("coordinateSystemType")),
    readCoordinateSystemOrigin_(portDict.found("coordinateSystemOrigin")),
    readCoordinateRotationType_(portDict.found("coordinateRotationType")),
    readCoordinateRotationE3_(portDict.found("coordinateRotationE3")),    
    readPortSTLPatchesToMove_(portDict.found("portSTLPatchesToMove")),
    readPortActiveEnginePhases_(portDict.found("portActiveEnginePhases")),
    
    deltaThetaMin_(portDict.lookupOrDefault<scalar>("deltaThetaMin", 1e-3)),
    thetaAtMinDisplacement_(0.0),
    thetaAtMaxDisplacement_(180.0)
{
    Info << nl << "---> enginePortSTL called '" << name_ << "' features:" << endl;

    Info << "type = " << typeName_ << endl;
    Info << "cylNumb = " << cylNumb_ << endl;
    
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
    
    if(portDict_.found("deltaThetaMin"))
    {
        Info << "USER-DEFINED deltaThetaMin = " << deltaThetaMin_ << " [CAD]" << endl;
    }
    else
    {
        Info << "deltaThetaMin = " << deltaThetaMin_ << " [CAD]" << endl;
    }
    
    if(readPortActiveEnginePhases_)
    {
        Info << "USER-DEFINED portActiveEnginePhases = " << portActiveEnginePhases_ << endl;
    }
    
    //- Check if found list of patches to move
    checkFoundSTLPatchesToMove();
    
    //- Update crank-angles with piston at TDC and BDC
    calcThetaAtTDCAndBDC();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::vector Foam::enginePortSTL::relativeDisplacementFromTDC
(
    const scalar& crankAngle
)
{
    //- Relative displacement calculation
    scalar relDisp = 0.0;
    
    //- Initialize displacement vector
    vector relDispVector = vector::zero;
    
    if(type_ == epLINER_GENERIC)
    {
        relDisp = userMotion(crankAngle);
    }
    else if
    (
        type_ == epLINER_PISTON_MOTION
        ||
        type_ == epPISTON_CREVICE
    )
    {
        relDisp = relativeDistanceFromTDC(crankAngle);
    }
    else
    {
        //Relative displacement already 0 because static port.
    }
    
    if
    ( 
        relDisp < -SMALL
        &&
        !(type_ == epLINER_GENERIC)
    )
    {
        FatalErrorIn("enginePortSTL::relativeDisplacementFromTDC()") << nl
        << "Relative port displacement from TDC is negative (piston surpasses TDC position)." << nl
        << "Please check engine parameters definition." << endl
        << exit(FatalError);
    }
    else
    {
        if
        (
            type_ == epLINER_GENERIC
            ||
            type_ == epLINER_PISTON_MOTION
            ||
            type_ == epPISTON_CREVICE
        )
        {
            //  Change of sign because piston axis points 
            //  towards the cylinder head (TDC)
            relDisp *= -1.0;
            
            relDispVector = relDisp*coordinateRotationE3_;
        }
    }
    
    return relDispVector;
}



Foam::vector Foam::enginePortSTL::relativeDisplacementFromTDCToBDC()
{   
    //- Relative displacement calculation from TDC to BDC
    scalar relDisp = 0.0;
    
    //- Initialize displacement vector
    vector relDispVector = vector::zero;
    
    
    if(type_ == epLINER_GENERIC)
    {
        relDisp = userMotion(thetaAtMaxDisplacement_);
    }
    else if
    (
        type_ == epLINER_PISTON_MOTION
        ||
        type_ == epPISTON_CREVICE
    )
    {
        relDisp = relativeDistanceFromTDC(thetaAtMaxDisplacement_);
    }
    else
    {
        //Relative displacement already 0 because static port.
    }
    
    
    if
    (
        type_ == epLINER_GENERIC
        ||
        type_ == epLINER_PISTON_MOTION
        ||
        type_ == epPISTON_CREVICE
    )
    {
        //  Change of sign because piston axis points 
        //  towards the cylinder head (TDC)
        relDisp *= -1.0;
        
        relDispVector = relDisp*coordinateRotationE3_;
    }
        
        
    return relDispVector;
}



Foam::vector Foam::enginePortSTL::absoluteDisplacement
(
    const scalar& userTrasl
)
{
    Info << "     Port STL called '" << name_ << "' will be moved of " << userTrasl*1e3 
         << " [mm] with respect to its position (if positive, towards the user-defined direction;"
            " if negative, opposite to the user-defined direction)" << endl;
         
    vector absDispVector = userTrasl*coordinateRotationE3_;
    
    return absDispVector;
}

