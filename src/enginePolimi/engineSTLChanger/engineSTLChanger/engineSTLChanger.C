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

#include "engineSTLChanger.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::engineSTLChanger::moveSTLPoints
(
    const vector& surfaceDisplacement,
    const labelList& patchesIndexes,
    const List<labelledTri>& labelledSTLSurf,
    pointField& STLPoints
)
{
    boolList moved(STLPoints.size(), false);
    
    forAll(patchesIndexes, patchN)
    {
        forAll(labelledSTLSurf, i)
        {
            if(labelledSTLSurf[i].region() == patchesIndexes[patchN])
            {
                forAll(labelledSTLSurf[i], j)
                {
                    if(!moved[labelledSTLSurf[i][j]])
                    {
                        STLPoints[labelledSTLSurf[i][j]] += surfaceDisplacement;
                        moved[labelledSTLSurf[i][j]] = true;
                    }
                }
            }
        }
    }   
    
    return;
}


Foam::labelList Foam::engineSTLChanger::getPatchesToMoveIndexes
(
    const wordList& patchesToMoveNames
)
{
    //- Create labelList for patchesToMoveNames
    labelList patchesToMoveIndexes(patchesToMoveNames.size(),-1);
    
    forAll(engineSTLSurf_.patches(), patchN)
    {
        forAll(patchesToMoveNames, i)
        {
            if(patchesToMoveNames[i] == engineSTLSurf_.patches()[patchN].name())
            {
                Info << "     Moving patch: " << patchesToMoveNames[i] << endl;
                patchesToMoveIndexes[i] = patchN;
            }
        }
    }
    
    //- Check if missing patches
    DynamicList<word> missingPatchesNames(0);
    label countMissingPatches = 0;
    
    forAll(patchesToMoveIndexes, patchI)
    {
        if(patchesToMoveIndexes[patchI] < 0)
        {
            missingPatchesNames.append(patchesToMoveNames[patchI]);
            countMissingPatches++;
        }
    }
    
    if(countMissingPatches > 0)
    {
        FatalErrorIn("engineSTLChanger::getPatchesToMoveIndexes()") << nl
        << "N. " << countMissingPatches << " patches called " << missingPatchesNames
        << " do not exist inside the engineSTL." << nl
        << "Please check their definition." << endl
        << exit(FatalError);
    }
    
    return patchesToMoveIndexes;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::engineSTLChanger::engineSTLChanger
(
    const fileName& rootPath,
    const fileName& caseName,
    const fileName& constantName,
    const fileName& systemName,
    const dictionary& dict,
	const triSurface& engineSTLSurf,
    const scalar& cycleDuration
)
:
    dict_(dict),
    engineSTLSurf_(engineSTLSurf),
    valvesSTL_
    (
        cycleDuration,
        rootPath+"/"+caseName+"/"+constantName,
        dict.lookup("valveFeatures") 
    ),
    cCRPistonSTL_
    (
        rootPath,
        caseName,
        caseName, //CHECK!!
        "controlDict",  //CHECK!!
        dict.lookup("pistonFeatures") 
    ),
    portsSTL_
    (
        cycleDuration,
        rootPath,
        caseName,
        constantName,
        caseName, //CHECK!!
        "controlDict",  //CHECK!!
        dict.lookup("portFeatures") 
    )
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::triSurface Foam::engineSTLChanger::moveEngineSTL
(
    const scalar& crankAngle,
    const wordList& keepOpenEngineValvesSTLTypes,
    const wordList& keepClosedEngineValvesSTLTypes
)
{
    //- Extract points from original STL surface
    pointField engineSTLPoints(engineSTLSurf_.points());
    
    //- Convert original STL surface from triSurface to faceList
    List<labelledTri> labelledEngineSTLSurf(engineSTLSurf_);
    
    //- Create list of engineValvesSTL types that must be kept opened
    List<Foam::engineValveSTL::engineValveType> engineValvesSTLTypesToKeepOpen(keepOpenEngineValvesSTLTypes.size());
    
    forAll(keepOpenEngineValvesSTLTypes, typeI)
    {
        engineValvesSTLTypesToKeepOpen[typeI] = Foam::engineValveSTL::wordToEngineValveType(keepOpenEngineValvesSTLTypes[typeI]);
    }
    
    //- Create list of engineValvesSTL types that must be closed
    List<Foam::engineValveSTL::engineValveType> engineValvesSTLTypesToKeepClosed(keepClosedEngineValvesSTLTypes.size());
    
    forAll(keepClosedEngineValvesSTLTypes, typeI)
    {
        engineValvesSTLTypesToKeepClosed[typeI] = Foam::engineValveSTL::wordToEngineValveType(keepClosedEngineValvesSTLTypes[typeI]);
    }
    
    //- Move ALL ENGINE VALVES
    forAll(valvesSTL_, valveI)
    {
        Info << "---> Moving engineValveSTL called " << valvesSTL_[valveI].name() << endl;
        
        //- Check if this valve type must be kept opened
        bool keepOpenValveI = false;
        
        forAll(engineValvesSTLTypesToKeepOpen, typeI)
        {
            Foam::engineValveSTL::engineValveType typeToKeepOpen = engineValvesSTLTypesToKeepOpen[typeI];
            
            if(typeToKeepOpen == valvesSTL_[valveI].type())
            {
                Info << "     This valve is of type '" << valvesSTL_[valveI].typeName() << "' hence it will be kept open." << endl;
                keepOpenValveI = true;
                break;
            }
        }
        
        //- Check if this valve type must be closed
        bool keepClosedValveI = false;
        
        forAll(engineValvesSTLTypesToKeepClosed, typeI)
        {
            Foam::engineValveSTL::engineValveType typeToKeepClosed = engineValvesSTLTypesToKeepClosed[typeI];
            
            if(typeToKeepClosed == valvesSTL_[valveI].type())
            {
                Info << "     This valve is of type '" << valvesSTL_[valveI].typeName() << "' hence it will be closed." << endl;
                keepClosedValveI = true;
                break;
            }
        }
        
        //- Get relative displacement
        vector curRelDispl = valvesSTL_[valveI].relativeDisplacementFromMinLift
                                                    (
                                                        crankAngle, 
                                                        keepOpenValveI, 
                                                        keepClosedValveI
                                                    );
        
        //- Get list of patches to move
        wordList valveSTLPatchesToMoveNames = valvesSTL_[valveI].valveSTLPatchesToMove();
        
        //- Check if patches exist
        labelList valveSTLPatchesToMoveIndexes = getPatchesToMoveIndexes(valveSTLPatchesToMoveNames);
        
        //- Move points
        moveSTLPoints
        (
            curRelDispl,
            valveSTLPatchesToMoveIndexes,
            labelledEngineSTLSurf,
            engineSTLPoints
        );
        
        Info << "     Moved engine STL points" << endl;
    }
    
    //- Move ALL PISTONS
    forAll(cCRPistonSTL_, pistonI)
    {
        Info << "---> Moving crankConRodPistonSTL called " << cCRPistonSTL_[pistonI].name() << endl;

        //- Get relative displacement
        vector curRelDispl = cCRPistonSTL_[pistonI].relativeDisplacementFromTDC(crankAngle);
        
        //- Get list of patches to move
        wordList pistonSTLPatchesToMoveNames = cCRPistonSTL_[pistonI].pistonSTLPatchesToMove();
        
        //- Get list of patches to deform
        wordList linerSTLPatchesToMoveNames = cCRPistonSTL_[pistonI].linerSTLPatchesToMove();
        
        //- Check if patches exist
        labelList pistonSTLPatchesToMoveIndexes = getPatchesToMoveIndexes(pistonSTLPatchesToMoveNames);
        labelList linerSTLPatchesToMoveIndexes = getPatchesToMoveIndexes(linerSTLPatchesToMoveNames);
        
        //---> IMPLEMENT accordion movement of linerSTL points!!
        //- Move points
        moveSTLPoints
        (
            curRelDispl,
            pistonSTLPatchesToMoveIndexes,
            labelledEngineSTLSurf,
            engineSTLPoints
        );
        
        Info << "     Moved engine STL points" << endl;
    }
    
    //- Move ALL ENGINE PORTS
    forAll(portsSTL_, portI)
    {
        //- Get port type to define if move or not
        enginePortSTL::enginePortType typePortI = portsSTL_[portI].type();
        
        if
        (
            typePortI == enginePortSTL::epLINER_STATIC
            ||
            typePortI == enginePortSTL::epCYLHEAD_STATIC
        )
        {
            Info << "---> enginePortSTL called " << portsSTL_[portI].name() 
                 << " is STATIC. Hence engine STL points will NOT be moved."<< endl;  
        }
        else
        {
            Info << "---> Moving enginePortSTL called " << portsSTL_[portI].name() << endl;

            //- Get relative displacement
            vector curRelDispl = portsSTL_[portI].relativeDisplacementFromTDC(crankAngle);
            
            //- Get list of patches to move
            wordList portSTLPatchesToMoveNames = portsSTL_[portI].portSTLPatchesToMove();
            
            //- Check if patches exist
            labelList portSTLPatchesToMoveIndexes = getPatchesToMoveIndexes(portSTLPatchesToMoveNames);
            
            //- Move points
            moveSTLPoints
            (
                curRelDispl,
                portSTLPatchesToMoveIndexes,
                labelledEngineSTLSurf,
                engineSTLPoints
            );
            
            Info << "     Moved engine STL points" << endl;
        }
    }
    
    //- Create movedSTL surface from moved points 
    //  and old STL triangles and patches
    triSurface movedSTLSurf
    (
        labelledEngineSTLSurf,
        engineSTLSurf_.patches(),
        engineSTLPoints,
        true
    );
    
    return movedSTLSurf;
}


Foam::triSurface Foam::engineSTLChanger::closedValvPistTDCEngineSTL()
{
    //- Extract points from original STL surface
    pointField engineSTLPoints(engineSTLSurf_.points());
    
    //- Convert original STL surface from triSurface to faceList
    List<labelledTri> labelledEngineSTLSurf(engineSTLSurf_);
    
    //- Close ALL ENGINE VALVES
    forAll(valvesSTL_, valveI)
    {
        Info << "---> Move engineValveSTL called " << valvesSTL_[valveI].name() 
             << " from its minimum lift position to close it." << endl;

        //- Get relative displacement
        vector curRelDispl = valvesSTL_[valveI].relativeDisplacementToClose();
        
        //- Get list of patches to move
        wordList valveSTLPatchesToMoveNames = valvesSTL_[valveI].valveSTLPatchesToMove();
        
        //- Check if patches exist
        labelList valveSTLPatchesToMoveIndexes = getPatchesToMoveIndexes(valveSTLPatchesToMoveNames);
        
        //- Move points
        moveSTLPoints
        (
            curRelDispl,
            valveSTLPatchesToMoveIndexes,
            labelledEngineSTLSurf,
            engineSTLPoints
        );
        
        Info << "     Moved engine STL points" << endl;
    }
    
    //  --> ALL PISTONS are ALREADY at their TDC 
    //      No need to move points
    
    //  --> ALL PORTS are ALREADY at their position with piston at TDC 
    //      No need to move points
    
    //- Create movedSTL surface from moved points 
    //  and old STL triangles and patches
    triSurface movedSTLSurf
    (
        labelledEngineSTLSurf,
        engineSTLSurf_.patches(),
        engineSTLPoints,
        true
    );
    
    return movedSTLSurf;
}


Foam::triSurface Foam::engineSTLChanger::closedValvPistBDCEngineSTL()
{
    //- Extract points from original STL surface
    pointField engineSTLPoints(engineSTLSurf_.points());
    
    //- Convert original STL surface from triSurface to faceList
    List<labelledTri> labelledEngineSTLSurf(engineSTLSurf_);
    
    //- Close ALL ENGINE VALVES
    forAll(valvesSTL_, valveI)
    {
        Info << "---> Move engineValveSTL called " << valvesSTL_[valveI].name() 
             << " from its minimum lift position to close it." << endl;

        //- Get relative displacement
        vector curRelDispl = valvesSTL_[valveI].relativeDisplacementToClose();
        
        //- Get list of patches to move
        wordList valveSTLPatchesToMoveNames = valvesSTL_[valveI].valveSTLPatchesToMove();
        
        //- Check if patches exist
        labelList valveSTLPatchesToMoveIndexes = getPatchesToMoveIndexes(valveSTLPatchesToMoveNames);
        
        //- Move points
        moveSTLPoints
        (
            curRelDispl,
            valveSTLPatchesToMoveIndexes,
            labelledEngineSTLSurf,
            engineSTLPoints
        );
        
        Info << "     Moved engine STL points" << endl;
    }
    
    //- Move ALL PISTONS to BDC
    forAll(cCRPistonSTL_, pistonI)
    {
        Info << "---> Moving crankConRodPistonSTL called " << cCRPistonSTL_[pistonI].name() 
             << " from its TDC to its BDC (maximum volume position)." << endl;

        //- Get relative displacement
        vector curRelDispl = cCRPistonSTL_[pistonI].relativeDisplacementFromTDCToBDC();
        
        //- Get list of patches to move
        wordList pistonSTLPatchesToMoveNames = cCRPistonSTL_[pistonI].pistonSTLPatchesToMove();
        
        //- Get list of patches to deform
        wordList linerSTLPatchesToMoveNames = cCRPistonSTL_[pistonI].linerSTLPatchesToMove();
        
        //- Check if patches exist
        labelList pistonSTLPatchesToMoveIndexes = getPatchesToMoveIndexes(pistonSTLPatchesToMoveNames);
        labelList linerSTLPatchesToMoveIndexes = getPatchesToMoveIndexes(linerSTLPatchesToMoveNames);
        
        //---> IMPLEMENT accordion movement of linerSTL points!!
        //- Move points
        moveSTLPoints
        (
            curRelDispl,
            pistonSTLPatchesToMoveIndexes,
            labelledEngineSTLSurf,
            engineSTLPoints
        );
        
        Info << "     Moved engine STL points" << endl;
    }
    
    //- Move ALL ENGINE PORTS at position with piston at BDC
    forAll(portsSTL_, portI)
    {
        //- Get port type to define if move or not
        enginePortSTL::enginePortType typePortI = portsSTL_[portI].type();
        
        if
        (
            typePortI == enginePortSTL::epLINER_STATIC
            ||
            typePortI == enginePortSTL::epCYLHEAD_STATIC
        )
        {
            Info << "---> enginePortSTL called " << portsSTL_[portI].name() 
                 << " is STATIC. Hence engine STL points will NOT be moved."<< endl;  
        }
        else
        {
            Info << "---> Moving enginePortSTL called " << portsSTL_[portI].name() 
                 << " from its position with piston at TDC to BDC (maximum volume position)." << endl;

            //- Get relative displacement
            vector curRelDispl = portsSTL_[portI].relativeDisplacementFromTDCToBDC();
            
            //- Get list of patches to move
            wordList portSTLPatchesToMoveNames = portsSTL_[portI].portSTLPatchesToMove();
            
            //- Check if patches exist
            labelList portSTLPatchesToMoveIndexes = getPatchesToMoveIndexes(portSTLPatchesToMoveNames);
            
            //- Move points
            moveSTLPoints
            (
                curRelDispl,
                portSTLPatchesToMoveIndexes,
                labelledEngineSTLSurf,
                engineSTLPoints
            );
            
            Info << "     Moved engine STL points" << endl;
        }
    }
    
    //- Create movedSTL surface from moved points 
    //  and old STL triangles and patches
    triSurface movedSTLSurf
    (
        labelledEngineSTLSurf,
        engineSTLSurf_.patches(),
        engineSTLPoints,
        true
    );
    
    return movedSTLSurf;
}


Foam::triSurface Foam::engineSTLChanger::manualMoveEngineSTL
(
    const boolList& moveEngineValve,
    const scalarList& userLiftList,
    const boolList& moveCrankConRodPiston,
    const scalarList& userTraslList,
    const boolList& moveEnginePort,
    const scalarList& userMoveList
)
{
    //- Extract points from original STL surface
    pointField engineSTLPoints(engineSTLSurf_.points());
    
    //- Convert original STL surface from triSurface to faceList
    List<labelledTri> labelledEngineSTLSurf(engineSTLSurf_);
    
    //- Move ALL ENGINE VALVES
    forAll(valvesSTL_, valveI)
    {
        if(moveEngineValve[valveI])
        {
            Info << "---> Moving engineValveSTL called " << valvesSTL_[valveI].name() << endl;

            //- Get absolute displacement (from valve seat)
            vector curAbsDispl = valvesSTL_[valveI].absoluteDisplacement(userLiftList[valveI]);
            
            //- Get list of patches to move
            wordList valveSTLPatchesToMoveNames = valvesSTL_[valveI].valveSTLPatchesToMove();
            
            //- Check if patches exist
            labelList valveSTLPatchesToMoveIndexes = getPatchesToMoveIndexes(valveSTLPatchesToMoveNames);
            
            //- Move points
            moveSTLPoints
            (
                curAbsDispl,
                valveSTLPatchesToMoveIndexes,
                labelledEngineSTLSurf,
                engineSTLPoints
            );
            
            Info << "     Moved engine STL points" << endl;
        }
        else
        {
            Info << "---> engineValveSTL called " << valvesSTL_[valveI].name() << " will NOT be moved." << endl;
        }
    }
    
    //- Move ALL PISTONS
    forAll(cCRPistonSTL_, pistonI)
    {
        if(moveCrankConRodPiston[pistonI])
        {
            Info << "---> Moving crankConRodPistonSTL called " << cCRPistonSTL_[pistonI].name() << endl;

            //- Get absolute displacement
            vector curAbsDispl = cCRPistonSTL_[pistonI].absoluteDisplacement(userTraslList[pistonI]);
            
            //- Get list of patches to move
            wordList pistonSTLPatchesToMoveNames = cCRPistonSTL_[pistonI].pistonSTLPatchesToMove();
            
            //- Get list of patches to deform
            wordList linerSTLPatchesToMoveNames = cCRPistonSTL_[pistonI].linerSTLPatchesToMove();
            
            //- Check if patches exist
            labelList pistonSTLPatchesToMoveIndexes = getPatchesToMoveIndexes(pistonSTLPatchesToMoveNames);
            labelList linerSTLPatchesToMoveIndexes = getPatchesToMoveIndexes(linerSTLPatchesToMoveNames);
            
            //---> IMPLEMENT accordion movement of linerSTL points!!
            //- Move points
            moveSTLPoints
            (
                curAbsDispl,
                pistonSTLPatchesToMoveIndexes,
                labelledEngineSTLSurf,
                engineSTLPoints
            );
            
            Info << "     Moved engine STL points" << endl;
        }
        else
        {
            Info << "---> crankConRodPistonSTL called " << cCRPistonSTL_[pistonI].name() << " will NOT be moved." << endl;
        }
    }
    
    //- Move ALL ENGINE PORTS
    forAll(portsSTL_, portI)
    {
        //- Get port type to define if move or not
        enginePortSTL::enginePortType typePortI = portsSTL_[portI].type();
        
        if
        (
            typePortI == enginePortSTL::epLINER_STATIC
            ||
            typePortI == enginePortSTL::epCYLHEAD_STATIC
        )
        {
            Info << "---> enginePortSTL called " << portsSTL_[portI].name() 
                 << " is STATIC. Hence engine STL points will NOT be moved."<< endl;  
        }
        else
        {
            if(moveEnginePort[portI])
            {
                Info << "---> Moving enginePortSTL called " << portsSTL_[portI].name() << endl;

                //- Get relative displacement
                vector curRelDispl = portsSTL_[portI].absoluteDisplacement(userMoveList[portI]);
                
                //- Get list of patches to move
                wordList portSTLPatchesToMoveNames = portsSTL_[portI].portSTLPatchesToMove();
                
                //- Check if patches exist
                labelList portSTLPatchesToMoveIndexes = getPatchesToMoveIndexes(portSTLPatchesToMoveNames);
                
                //- Move points
                moveSTLPoints
                (
                    curRelDispl,
                    portSTLPatchesToMoveIndexes,
                    labelledEngineSTLSurf,
                    engineSTLPoints
                );
                
                Info << "     Moved engine STL points" << endl;
            }
            else
            {
                Info << "---> enginePortSTL called " << portsSTL_[portI].name() << " will NOT be moved." << endl;
            }
        }
    }
    
    //- Create movedSTL surface from moved points 
    //  and old STL triangles and patches
    triSurface movedSTLSurf
    (
        labelledEngineSTLSurf,
        engineSTLSurf_.patches(),
        engineSTLPoints,
        true
    );
    
    return movedSTLSurf;
}


