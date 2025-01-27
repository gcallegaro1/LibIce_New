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

#include "crankConRodPistonSTL.H"
#include "interpolateXY.H"
#include "IFstream.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    //- Piston type names
    template<> 
    const char* Foam::NamedEnum
    <
        Foam::crankConRodPistonSTL::crankConRodPistonType, 
        3
    >::names[] =
    {
        "generic",
        "compressor",
        "expander"
    };

    //- Piston type name
    const NamedEnum<crankConRodPistonSTL::crankConRodPistonType, 3> 
        crankConRodPistonSTL::crankConRodPistonTypeName_;
}

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //

typename Foam::crankConRodPistonSTL::crankConRodPistonType
Foam::crankConRodPistonSTL::wordToCrankConRodPistonType(const word& type)
{
    crankConRodPistonType pistonType = ccrpGENERIC;

    if (type == crankConRodPistonTypeName_[ccrpGENERIC])
    {
        pistonType = ccrpGENERIC;
    }
    else if (type == crankConRodPistonTypeName_[ccrpCOMPRESSOR])
    {
        pistonType = ccrpCOMPRESSOR;
    }
    else if (type == crankConRodPistonTypeName_[ccrpEXPANDER])
    {
        pistonType = ccrpEXPANDER;
    }
    else
    {
        FatalErrorInFunction
            << "Invalid crankConRodPistonType " << type
            << ".  Valid types are:" << crankConRodPistonTypeName_.words()
            << exit(FatalError);
    }

    return pistonType;
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::crankConRodPistonSTL::relativeDistanceFromTDC
(
    const scalar& crankAngle
)
{
    return runTime_.pistonPosition(crankAngle);
}


void Foam::crankConRodPistonSTL::calcThetaAtTDCAndBDC()
{
    Info << "---> Updating crank-angles with piston STL called '"
        << name_ << "' at TDC and BDC" << endl;
         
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


void Foam::crankConRodPistonSTL::calcCoordinateSystemOrigin()
{
    //TO BE IMPLEMENTED
}


void Foam::crankConRodPistonSTL::calcCoordinateRotationE3()
{
    //TO BE IMPLEMENTED
    
    // For now, init as Z axis
    
    coordinateRotationE3_[vector::Z] = 1;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::crankConRodPistonSTL::crankConRodPistonSTL
(
    const word& name,
    const dictionary& pistonDict,    
    const fileName& rootPath,
    const fileName& caseName,
    const fileName& globalCaseName,
    const fileName& controlDictName
)
:
    name_(name),
    pistonDict_(pistonDict),
    type_
    (
        wordToCrankConRodPistonType(pistonDict.lookup("type"))
    ),
    typeName_(crankConRodPistonTypeName_[type_]),
    cylNumb_(pistonDict.lookupOrDefault<label>("cylNumb",0)),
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
    runTime_(static_cast<crankConRod&>(runTimePtr_())), //CHECK!! 
    coordinateSystemType_(pistonDict.lookupOrDefault<word>("coordinateSystemType", "cartesian")),
    coordinateSystemOrigin_(pistonDict.lookupOrDefault<vector>("coordinateSystemOrigin", vector::zero)),
    coordinateRotationType_(pistonDict.lookupOrDefault<word>("coordinateRotationType", "cylindrical")),
    coordinateRotationE3_(pistonDict.lookupOrDefault<vector>("coordinateRotationE3", vector::zero)),  
      
    pistonSTLPatchesToMove_
    (
        pistonDict.lookupOrDefault<wordList>
        (
            "pistonSTLPatchesToMove", 
            wordList(1,"piston")
        )
    ),
    
    linerSTLPatchesToMove_
    (
        pistonDict.lookupOrDefault<wordList>
        (
            "linerSTLPatchesToMove", 
            wordList(1,"liner")
        )
    ),
    
    readCylNumb_(pistonDict.found("cylNumb")),
    readCoordinateSystemType_(pistonDict.found("coordinateSystemType")),
    readCoordinateSystemOrigin_(pistonDict.found("coordinateSystemOrigin")),
    readCoordinateRotationType_(pistonDict.found("coordinateRotationType")),
    readCoordinateRotationE3_(pistonDict.found("coordinateRotationE3")),    
    readPistonSTLPatchesToMove_(pistonDict.found("pistonSTLPatchesToMove")),
    readLinerSTLPatchesToMove_(pistonDict.found("linerSTLPatchesToMove")),
    
    deltaThetaMin_(pistonDict.lookupOrDefault<scalar>("deltaThetaMin", 1e-3)),
    thetaAtMinDisplacement_(0.0),
    thetaAtMaxDisplacement_(180.0)
{
    Info << nl << "---> crankConRodPistonSTL called '" << name_ << "' features:" << endl;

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
    
    if(readPistonSTLPatchesToMove_)
    {
        Info << "USER-DEFINED pistonSTLPatchesToMove = " << pistonSTLPatchesToMove_ << endl;
    }
    else
    {
        Info << "pistonSTLPatchesToMove = " << pistonSTLPatchesToMove_ << endl;
    }
    
    if(readLinerSTLPatchesToMove_)
    {
        Info << "USER-DEFINED linerSTLPatchesToMove = " << linerSTLPatchesToMove_ << endl;
    }
    else
    {
        Info << "linerSTLPatchesToMove = " << linerSTLPatchesToMove_ << endl;
    }
    
    if(pistonDict_.found("deltaThetaMin"))
    {
        Info << "USER-DEFINED deltaThetaMin = " << deltaThetaMin_ << " [CAD]" << endl;
    }
    else
    {
        Info << "deltaThetaMin = " << deltaThetaMin_ << " [CAD]" << endl;
    }
    
    //- Update crank-angles with piston at TDC and BDC
    calcThetaAtTDCAndBDC();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::vector Foam::crankConRodPistonSTL::relativeDisplacementFromTDC
(
    const scalar& crankAngle
)
{
    //- Relative displacement calculation, according to crankConRod kinematics
    scalar relDisp = relativeDistanceFromTDC(crankAngle);
    
    //- Initialize displacement vector and check if valve has to be
    //  opened or closed
    vector relDispVector = vector::zero;
    
    if( relDisp < -SMALL )
    {
        FatalErrorIn("crankConRodPistonSTL::relativeDisplacementFromTDC()") << nl
        << "Relative piston displacement from TDC is negative (piston surpasses TDC position)." << nl
        << "Please check engine parameters definition." << endl
        << exit(FatalError);
    }
    else
    {
        //  Change of sign because piston axis points 
        //  towards the cylinder head (TDC)
        relDisp *= -1.0;
        
        relDispVector = relDisp*coordinateRotationE3_;
    }
    
    return relDispVector;
}



Foam::vector Foam::crankConRodPistonSTL::relativeDisplacementFromTDCToBDC()
{   
    //- Relative displacement calculation from TDC to BDC
    scalar relDisp = relativeDistanceFromTDC(thetaAtMaxDisplacement_);
    
    //  Change of sign because piston axis points 
    //  towards the cylinder head (TDC)
    relDisp *= -1.0;
    
    vector relDispVector = relDisp*coordinateRotationE3_;
    
    return relDispVector;
}



Foam::vector Foam::crankConRodPistonSTL::absoluteDisplacement
(
    const scalar& userTrasl
)
{
    Info << "     Piston STL called '" << name_ << "' will be moved of " << userTrasl*1e3 
         << " [mm] with respect to its position (if positive, towards TDC; if negative, towards BDC)" << endl;
         
    vector absDispVector = userTrasl*coordinateRotationE3_;
    
    return absDispVector;
}

