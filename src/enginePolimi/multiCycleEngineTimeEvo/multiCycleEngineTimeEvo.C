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

#include "multiCycleEngineTimeEvo.H"


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::multiCycleEngineTimeEvo::operator=(const multiCycleEngineTimeEvo& rhs)
{
    // Check for assignment to self
    if (this == &rhs)
    {
        FatalErrorIn("Foam::multiCycleEngineTimeEvo::operator=(const Foam::multiCycleEngineTimeEvo&)")
            << "Attempted assignment to self"
            << abort(FatalError);
    }
    
    return;
}


void Foam::multiCycleEngineTimeEvo::getMultiMeshStartEndTimes
(
    const scalar& startTime,
    const scalar& endTime,
    const word& casePath,
    DynamicList<word>& meshesNames,
    DynamicList<word>& meshNamesPrefix,
    DynamicList<scalar>& meshesStartTimes,
    DynamicList<scalar>& meshesEndTimes,  
    const bool& checkValidMeshList,
    const bool& debug,
    const word meshDurationFileName
)
{
    //- Get lists of:
    //  1) mesh names
    //  2) mesh start-times
    //  in between startTime and endTime.
    //
    //  -) If startTime/endTime is in between two consecutive meshes, get the startTime/endTime of that mesh, respectively.
    //  -) If startTime is equal to a mesh start-time, get the startTime of that mesh.
    //  -) If endTime is equal to a mesh start-time, get as endTime the startTime of that mesh. //<<--- IS THIS OK?
    //  -) If endTime is > of 1 cycle duration (cycleStartTime_ + cycleDuration_), limit endTime at the 1 cycle duration.
    //
    //  Mehses will be order on the basis of the crank-angle time, independently on their meshType.
    
    scalar tol = 0.001;
    
    //- Define path for mesh search
    word pathForNextMesh = casePath+"/"; //It must end with "/"
    const char *pathForNextMeshChar = (pathForNextMesh).c_str();
            
    //- Round start/end times
    scalar startTimeRounded = roundScalar(startTime,1);
    scalar endTimeRounded = roundScalar(endTime,1);
    
    //- Reset meshes lists to 0 elements
    meshesNames.clear();
    meshNamesPrefix.clear();
    meshesStartTimes.clear();
    meshesEndTimes.clear();
    
    //- Create list of bad duration meshes
    DynamicList<word> badDurationMeshesNames(0);
    DynamicList<scalar> badDurationMeshesMaxDur(0);
    DynamicList<scalar> badDurationMeshesEndTimes(0);

    //- Define maximum durations of meshes at same time 
    DynamicList<scalar> maxDurationMeshesAtSameTimeI(0);
    
    //- Define minimum mesh time below which no mesh 
    //  has to be searched.
    scalar minGlobalMeshTimeVal = (cycleStartTime_-tol);
    
    scalar overallStartTime = startTimeRounded;
    label nIter = 0;

    do
    {
        label meshTypeNumb = meshTypesPrefix_.size();
        
        List<bool> meshDirExistsList(meshTypeNumb, false);
        List<word> lastMeshNameList(meshTypeNumb, "none");
        scalarList lastMeshTimeValList(meshTypeNumb, GREAT);
        scalarList lastMeshMaxDurationList(meshTypeNumb, -1.0);

        //- Read validity range of the following mesh
        //  or of the mesh where startTime/endTime
        //  are located, looping over all possible meshPrefix
        forAll(meshTypesPrefix_, meshTypeI)
        {
            //- Store prefix of typeI mesh                       
            word meshName = meshTypesPrefix_[meshTypeI];
            
            //- Define minimum mesh time below which no mesh 
            //  has to be searched.
            scalar minMeshTimeVal = minGlobalMeshTimeVal;
            
            //- Define maximum mesh duration
            scalar maxDurationMeshI = -1;

            //- Read validity range of the following mesh
            //  of meshTypeI or of the mesh of meshTypeI
            //  where startTime/endTime are located. 
            #include "readNextTypeIMeshValidityRange.H"

            //- Store all variables of the detected meshTypeI
            //---> Always the "meshDirExists"
            meshDirExistsList[meshTypeI] = meshDirExists;
            
            if(meshDirExists)
            {
                //- Store mesh name
                lastMeshNameList[meshTypeI] = lastMeshName;
                
                //- Store mesh start-time
                lastMeshTimeValList[meshTypeI] = lastMeshTimeVal;
                
                //- Store mesh maximum duration
                lastMeshMaxDurationList[meshTypeI] = maxDurationMeshI;
            }
            
        }
        
        //- Get:
        //  1) the minimum mesh start-time among available mesh types and
        //- 2) all mesh names and max durations with same minimum start-time 
        //     (more mesh types could have same start-time. E.g. at EVO, IVO, etc.)        
        scalar minLocalMeshTimeVal = GREAT;
        DynamicList<word> meshesNamesAtSameTime(0);
        DynamicList<word> meshesPrefixAtSameTime(0);
        
        forAll(lastMeshTimeValList, meshTypeI)
        {
            if
            (   meshDirExistsList[meshTypeI]
                &&
                lastMeshTimeValList[meshTypeI] < (minLocalMeshTimeVal+tol)
            )
            {
                if(lastMeshTimeValList[meshTypeI] > (minLocalMeshTimeVal-tol))
                {
                    // - Case meshStart == minTime  
                    
                    //- Append name if mesh start-time equal to previosuly find start time.
                    meshesNamesAtSameTime.append(lastMeshNameList[meshTypeI]);
                    maxDurationMeshesAtSameTimeI.append(lastMeshMaxDurationList[meshTypeI]);
                    meshesPrefixAtSameTime.append(meshTypesPrefix_[meshTypeI]);
                }
                else
                {
                    //- Reset meshes lists to 0 elements and append only this mesh
                    //  start-time, as it is strictly meshStart < minTime
                    meshesNamesAtSameTime.clear();
                    maxDurationMeshesAtSameTimeI.clear();
                    meshesPrefixAtSameTime.clear();
                    
                    meshesNamesAtSameTime.append(lastMeshNameList[meshTypeI]);
                    maxDurationMeshesAtSameTimeI.append(lastMeshMaxDurationList[meshTypeI]);
                    meshesPrefixAtSameTime.append(meshTypesPrefix_[meshTypeI]);
                }
                
                minLocalMeshTimeVal = lastMeshTimeValList[meshTypeI];
            }
        }
        
        

        label meshesNamesAtSameTimeSize = meshesNamesAtSameTime.size();
           
        if(meshesNamesAtSameTimeSize > 0)
        {
            //- Found at least 1 mesh
            
            //- Update minimum mesh time below which no mesh has to be searched.
            minGlobalMeshTimeVal = minLocalMeshTimeVal;

            if(minLocalMeshTimeVal < (endTimeRounded-tol))
            {
                //- Order loop over meshes with same start-time,
                //  according to previous meshTypesPrefix_ name list.
                forAll(meshesNamesAtSameTime, meshI)
                {
                    //- Store mesh name/names
                    meshesNames.append(meshesNamesAtSameTime[meshI]);
                    
                    //- Store prefix of mesh name/names
                    meshNamesPrefix.append(meshesPrefixAtSameTime[meshI]);
                    
                    //- Store mesh start-time
                    meshesStartTimes.append(minLocalMeshTimeVal);
                
                
                    
                    //- Find mesh end-time, namely:
                    //  -) for dynamic meshes: start-time of the following 
                    //     mesh of same type (check for bad duration);
                    //  -) for closed manifold meshes: lowest value between:
                    //     -> start-time of the following mesh of same type 
                    //     -> max duration
                    
                    //---> NEXT mesh prefix                      
                    word meshName = meshesPrefixAtSameTime[meshI];
                    
                    //---> Define minimum mesh time below which no  
                    //     NEXT mesh has to be searched.
                    scalar minMeshTimeVal = minLocalMeshTimeVal;
                    
                    //---> Define maximum mesh duration of NEXT mesh
                    scalar maxDurationMeshI = -1;
                    
                    //- Read validity range of the NEXT mesh
                    //  of meshTypeI or of the mesh of meshTypeI
                    //  where startTime/endTime are located. 
                    #include "readNextTypeIMeshValidityRange.H"
                    
                    
                    //- Calculate the lowest maximum time of the mesh list generation
                    //  If endTime is > of cycleEndTime_ = cycleStartTime_ + cycleDuration_, 
                    //  limit endTime at 1 cycle duration.
                    scalar minMaxTime = min(endTimeRounded,cycleEndTime_);
                    
                    scalar actualEndTime = -1;
                        
                    if(meshName == "case")
                    {
                        //- Dynamic mesh
                        
                        if
                        (   
                            meshDirExists
                            &&
                            (lastMeshTimeVal < minMaxTime)
                        )
                        {
                            //- Store mesh end-time as
                            //  NEXT mesh start-time
                            actualEndTime = lastMeshTimeVal;
                        }
                        else
                        {
                            //- In case endTime > of the mesh-time of last existing mesh
                            //  (no more NEXT mesh directories are found)
                            //  or if endTime < than next mesh start-time.
                            actualEndTime = minMaxTime;
                        }
                        
                        meshesEndTimes.append(actualEndTime);
                        
                        
                        //- Check for BAD DURATION meshes.
                        //- Check if last mesh duration is >= detected end time
                        if(checkValidMeshList)
                        {
                            if(!(maxDurationMeshesAtSameTimeI[meshI] > (actualEndTime-tol)))
                            {
                                badDurationMeshesNames.append(meshesNamesAtSameTime[meshI]);
                                badDurationMeshesMaxDur.append(maxDurationMeshesAtSameTimeI[meshI]);
                                badDurationMeshesEndTimes.append(actualEndTime);
                            }
                        }
                    }
                    else
                    {
                        //- Closed manifold (static) mesh
                        
                        if
                        (   
                            meshDirExists
                            &&
                            (lastMeshTimeVal < minMaxTime)
                            &&
                            (lastMeshTimeVal < maxDurationMeshesAtSameTimeI[meshI])
                        )
                        {
                            //- Store mesh end-time as
                            //  NEXT mesh start-time ONLY if its
                            //  start-time is lower than mesh max duration
                            actualEndTime = lastMeshTimeVal;
                        }
                        else
                        {
                            //- If NEXT mesh does not exist or has a 
                            //  start-time >= of:
                            //  1) mesh max duration or
                            //  2) minMaxTime
                            
                            if(maxDurationMeshesAtSameTimeI[meshI] < minMaxTime)
                            {
                                actualEndTime = maxDurationMeshesAtSameTimeI[meshI];
                            }
                            else
                            {
                                actualEndTime = minMaxTime;
                            }

                        }
                        
                        meshesEndTimes.append(actualEndTime);
                    
                    }
                }                                 
            }
            else
            {
                //- Already detected meshes up to endTime: exit!
                               
                break;
            }  
        }
        else
        {
            //- No more meshes found! --> Exit!
            
            break;
        }
        
        nIter++;
        
    }while(nIter < 100000);

    
    if(maxDurationMeshesAtSameTimeI.size() < 1)
    {
        FatalErrorIn("multiCycleEngineTimeEvo.C/getMultiMeshStartEndTimes")
            << "No meshes are found covering the engine cycle!" << nl
            << "    --> Please create the meshes!" << nl << nl
            << exit(FatalError);
    }

    
    //- Raise error if found bad meshes durations and print which are
    //  the meshes to improve.
    label badDurationMeshesSize = badDurationMeshesNames.size();
    
    if
    (
        checkValidMeshList
        &&
        badDurationMeshesSize > 0
    )
    {
        Info<< "--------------------------------" << endl;
        Info << "    BAD DURATION of DYNAMIC MESHES have been found!" << nl << endl;
        forAll(badDurationMeshesNames, meshI)
        {
            Info << "    Bad mesh n." << meshI << ":" << endl;
            Info << "    --> name = " << badDurationMeshesNames[meshI] << endl;
            Info << "    --> max duration = " << badDurationMeshesMaxDur[meshI] << endl;
            Info << "    --> required duration = " << badDurationMeshesEndTimes[meshI] << nl << endl;
        }
        
        FatalErrorIn("multiCycleEngineTimeEvo.C/getMultiMeshStartEndTimes")
            << "Improve previously listed meshes according to the required duration!" << nl << nl
            << exit(FatalError);
    }
    
    Info << nl << "List of start/end times for the current cycle simulation: " << endl;
    forAll(meshesNames, meshI)
    {
        Info << tab << "n." << meshI << " --> name = " << meshesNames[meshI] << ", with duration = "<< meshesStartTimes[meshI] << " - " << meshesEndTimes[meshI] << " [CAD]" << endl;
    }
    
    return;
}


void Foam::multiCycleEngineTimeEvo::getMultiMeshMapInfo
(
    const word& casePath,
    const DynamicList<word>& meshNamesPrefix,
    const DynamicList<word>& meshesNames,
    const DynamicList<scalar>& meshesEndTimes,
    DynamicList< DynamicList<word> >& meshNamesTargetMap,            
    DynamicList<bool>& meshNamesToMapToSubset,
    DynamicList< DynamicList< DynamicList<word> > >& targetSubsetNames,
    const bool& checkValidMeshList,
    const bool& debug,
    const word meshDurationFileName,
    const word meshSubRegionsFileName
)        
{
    scalar tol = 0.001;
    
    //- Define path for mesh search
    word pathForMesh = casePath+"/"; //It must end with "/"
    const char *pathForMeshChar = (pathForMesh).c_str();
    
    //- Reset meshes lists to 0 elements
    meshNamesTargetMap.clear();
    meshNamesToMapToSubset.clear();
    targetSubsetNames.clear();
    
    //- Loop over all source meshes
    forAll(meshNamesPrefix, sourceMeshI)
    {
        //- Get prefix of sourceMeshI
        word sourceMeshPrefix = meshNamesPrefix[sourceMeshI];
        
        
        //- Get targetTimeI to map sourceMeshI results
        scalar targetTimeI = meshesEndTimes[sourceMeshI];
        
        
        //- Handle: meshEndTime[sourceMeshI] == cycleEndTime_ 
        //          for multi-cycle simulations.
        if
        (
            (targetTimeI < cycleEndTime_+tol)
            &&
            (targetTimeI > cycleEndTime_-tol)
        )
        {
            targetTimeI = cycleStartTime_;
        }
        
        
        //- Handle: meshEndTime[sourceMeshI] == endTime_ < cycleEndTime_ 
        //          for partial-cycle simulations.
        bool foundAnticipatedEndTime = false;
        
        if(targetTimeI < cycleEndTime_)
        {
            if
            (
                (targetTimeI < endTime_+tol)
                &&
                (targetTimeI > endTime_-tol)
            )
            {
                targetTimeI = GREAT;
                foundAnticipatedEndTime = true;
            }
        }
        
        
        
        
        //- Get sourceMeshI sub-regions
        word meshName = meshesNames[sourceMeshI];
        #include "getMeshSubRegions.H"
        
        wordList sourceMeshSubRegions = currMeshSubRegions;
        
        
        //- Read features of the target mesh/meshes at targetTimeI, 
        //  looping over all possible meshPrefix.
        label meshTypeNumb = meshTypesPrefix_.size();
        
        List<bool> meshDirExistsList(meshTypeNumb, false);
        List<word> targetMeshNameList(meshTypeNumb, "none");

        forAll(meshTypesPrefix_, meshTypeI)
        {
            //- Store prefix of typeI mesh                       
            word meshName = meshTypesPrefix_[meshTypeI];
            
            //- Define the targetTimeI at which the mesh
            //  has to be searched.
            scalar meshTimeVal = targetTimeI;
            
            //- Define maximum mesh duration
            scalar maxDurationMeshI = -1;
            
            //- Read validity range of the mesh of meshTypeI
            //  at targetTimeI. 
            #include "readTypeIMeshValidityRangeAtTimeI.H"

            //- Store all variables of the detected meshTypeI
            //---> Always the "meshDirExists"
            meshDirExistsList[meshTypeI] = meshDirExists;
            
            if(meshDirExists)
            {
                //- Store mesh name
                targetMeshNameList[meshTypeI] = lastMeshName;
            }           
        }
        
        
        
        //- Get all mesh names and prefix available at the same targetTimeI
        //  (more mesh types could have same start-time. E.g. at EVO, IVO, etc.)        
        DynamicList<word> meshesNamesAtSameTargetTime(0);
        DynamicList<word> meshesPrefixAtSameTargetTime(0);
        
        forAll(meshDirExistsList, meshTypeI)
        {
            if(meshDirExistsList[meshTypeI])
            {
                //- Append name if mesh start-time equal to targetTimeI.
                meshesNamesAtSameTargetTime.append(targetMeshNameList[meshTypeI]);
                meshesPrefixAtSameTargetTime.append(meshTypesPrefix_[meshTypeI]);
            }
        }
        
        
        
        //- Get number of meshes at targetTimeI
        label meshesNamesAtSameTargetTimeSize = meshesNamesAtSameTargetTime.size();
           
        if(meshesNamesAtSameTargetTimeSize > 0)
        {
            //- Found at least 1 mesh
            
            DynamicList<word> emptyWordList(0);
            DynamicList< DynamicList<word> > emptyWordListSecond(0);
            emptyWordListSecond.append(emptyWordList);
            
            //- Append an empty list to meshNamesTargetMap, to store from 1 to 3
            //  mesh names as mapping target.            
            meshNamesTargetMap.append(emptyWordList);
            label lastIndexOfMeshNamesTargetMap = meshNamesTargetMap.size()-1;
            
            //- Append a default 'false' value to meshNamesToMapToSubset, then
            //  detect if maps to subset should be activated or not
            meshNamesToMapToSubset.append(false);
            label lastIndexOfMeshNamesToMapToSubset = meshNamesToMapToSubset.size()-1;
            
            //- Append an empty list to targetSubsetNames, to store from 1 to 3
            //  lists of mesh sub-set names as mapping target.
            targetSubsetNames.append(emptyWordListSecond);
            label lastIndexOfTargetSubsetNames = targetSubsetNames.size()-1;
            
            
            //- Loop over meshes with same start-time,
            //  according to previous meshTypesPrefix_ name list.
            forAll(meshesNamesAtSameTargetTime, targetMeshI)
            {
                //- Get last index of subset names list
                label lastIndexOfSubsetForMeshI = targetSubsetNames[lastIndexOfTargetSubsetNames].size()-1;
                
                //- Get targetMesh prefix
                word targetMeshPrefix = meshesPrefixAtSameTargetTime[targetMeshI];
                
                //- Get targetMesh sub-regions
                word meshName = meshesNamesAtSameTargetTime[targetMeshI];
                #include "getMeshSubRegions.H"
                
                wordList targetMeshSubRegions = currMeshSubRegions;
                
                
                //- Play with source-target mesh sub-regions
                label sourceSubRegionsNumb = sourceMeshSubRegions.size();
                label targetSubRegionsNumb = targetMeshSubRegions.size();
                
                if(sourceSubRegionsNumb == 1)
                {
                    //- Case: sourceMesh == 1 region
                    
                    word sourceRegName = sourceMeshSubRegions[0];
                    
                    if(targetSubRegionsNumb == 1)
                    {
                        //- Case: sourceMesh == 1 region AND targetMesh == 1 region
                                               
                        word targetRegName = targetMeshSubRegions[0];
                        
                        //- Check if single sub-regions are identical
                        if(sourceRegName == targetRegName)
                        {
                            //- Fill mapping informations
                            meshNamesTargetMap[lastIndexOfMeshNamesTargetMap].append(meshesNamesAtSameTargetTime[targetMeshI]);
                            meshNamesToMapToSubset[lastIndexOfMeshNamesToMapToSubset] = false;
                            targetSubsetNames[lastIndexOfTargetSubsetNames][lastIndexOfSubsetForMeshI].append("none");
                        }
                        else
                        {
                            //Do nothing, beacuse sourceMesh is a totally different region from targetMesh!
                        }
                    }
                    else
                    {
                        //- Case: sourceMesh == 1 region AND targetMesh > 1 region
                        
                        bool foundSourceInTarget = false;
                        
                        //- Check if single source sub-region is present inside target mesh
                        forAll(targetMeshSubRegions, subRegI)
                        {
                            word targetRegName = targetMeshSubRegions[subRegI];
                            
                            if(sourceRegName == targetRegName)
                            {
                                foundSourceInTarget = true;
                                break;
                            } 
                        }
                        
                        if(foundSourceInTarget)
                        {
                            //- Fill mapping informations with subset target
                            meshNamesTargetMap[lastIndexOfMeshNamesTargetMap].append(meshesNamesAtSameTargetTime[targetMeshI]);
                            meshNamesToMapToSubset[lastIndexOfMeshNamesToMapToSubset] = true;
                            targetSubsetNames[lastIndexOfTargetSubsetNames][lastIndexOfSubsetForMeshI].append(sourceRegName);
                        }
                        else
                        {
                            //Do nothing, beacuse sourceMesh is still DECOUPLED from targetMesh!
                        }
                    }
                }
                else
                {
                    //- Case: sourceMesh > 1 region
                    
                    if(targetSubRegionsNumb == 1)
                    {
                        //- Case: sourceMesh > 1 region AND targetMesh == 1 region
                        
                        word targetRegName = targetMeshSubRegions[0];                       
                        bool foundTargetInSource = false;
                        
                        //- Check if single target sub-region is present inside source mesh
                        forAll(sourceMeshSubRegions, subRegI)
                        {
                            word sourceRegName = sourceMeshSubRegions[subRegI];
                            
                            if(targetRegName == sourceRegName)
                            {
                                foundTargetInSource = true;
                                break;
                            } 
                        }
                        
                        if(foundTargetInSource)
                        {
                            //- Fill mapping informations (no need of subset target, as source mesh larger than target one)
                            meshNamesTargetMap[lastIndexOfMeshNamesTargetMap].append(meshesNamesAtSameTargetTime[targetMeshI]);
                            meshNamesToMapToSubset[lastIndexOfMeshNamesToMapToSubset] = false;
                            targetSubsetNames[lastIndexOfTargetSubsetNames][lastIndexOfSubsetForMeshI].append("none");
                        }
                        else
                        {
                            //Do nothing, beacuse sourceMesh is still DECOUPLED from targetMesh!
                        }
                    }
                    else
                    {
                        //- Case: sourceMesh > 1 region AND targetMesh > 1 region
                        
                        //- Get common subsets
                        DynamicList<word> commonSubset(0);
                        
                        //- Check if single source sub-region is present inside target mesh
                        forAll(sourceMeshSubRegions, sourceSubRegI)
                        {
                            word sourceRegName = sourceMeshSubRegions[sourceSubRegI];
                            
                            forAll(targetMeshSubRegions, targetSubRegI)
                            {
                                word targetRegName = targetMeshSubRegions[targetSubRegI];
                                
                                if(sourceRegName == targetRegName)
                                {
                                    commonSubset.append(sourceRegName);
                                } 
                            }
                        }
                        
                        label commonSubsetSize = commonSubset.size();
                        
                        if(commonSubsetSize > 0)
                        {
                            if(commonSubsetSize == targetSubRegionsNumb)
                            {
                                //- Case: All targetMeshRegions are included inside sourceMesh
                                //- Fill mapping informations (no need of subset target, as source mesh larger or equal to target one)
                                meshNamesTargetMap[lastIndexOfMeshNamesTargetMap].append(meshesNamesAtSameTargetTime[targetMeshI]);
                                meshNamesToMapToSubset[lastIndexOfMeshNamesToMapToSubset] = false;
                                targetSubsetNames[lastIndexOfTargetSubsetNames][lastIndexOfSubsetForMeshI].append("none");
                            }
                            else
                            {
                                //- Case: 1 or more targetMeshRegions are NOT included inside sourceMesh 
                                //          (independently if sourceMeshRegions > or < targetMeshRegions).
                                //- Fill mapping informations with MULTIPLE subsets target
                                meshNamesTargetMap[lastIndexOfMeshNamesTargetMap].append(meshesNamesAtSameTargetTime[targetMeshI]);
                                meshNamesToMapToSubset[lastIndexOfMeshNamesToMapToSubset] = true;
                                forAll(commonSubset, subI)
                                {
                                    targetSubsetNames[lastIndexOfTargetSubsetNames][lastIndexOfSubsetForMeshI].append(commonSubset[subI]);
                                }                                
                            }
                        }
                        else
                        {
                            //Do nothing, beacuse sourceMesh is still DECOUPLED from targetMesh!
                        }
                    }
                }
            }
            
            
            //- Check if found at least 1 target mesh for mapping current mesh source
            label meshNamesTargetMapForMeshISize = meshNamesTargetMap[lastIndexOfMeshNamesTargetMap].size();
            
            if(!(meshNamesTargetMapForMeshISize > 0))
            {
                FatalErrorIn("multiCycleEngineTimeEvo.C/getMultiMeshMapInfo")
                    << "Not mapping target has been detected at time " << targetTimeI << " for: " << nl
                    << tab << "Source mesh: name = " << meshesNames[sourceMeshI] << " with sub-regions = " << sourceMeshSubRegions << nl
                    << tab << "among the following target mesh names = " << meshesNamesAtSameTargetTime << nl << nl
                    << exit(FatalError);
            }
            
        }
        else
        {
            //- No meshes are found!
            
            if(foundAnticipatedEndTime)
            {
                //- No mapping is needed for this last case which ends
                //  at endTime_ < cycleEndTime_
                //- Fill DynamicLists with dummy entries.
                
                DynamicList<word> emptyWordList(0);
                DynamicList< DynamicList<word> > emptyWordListSecond(0);
                emptyWordListSecond.append(emptyWordList);
            
                //- Append an empty list to meshNamesTargetMap.            
                meshNamesTargetMap.append(emptyWordList);
                label lastIndexOfMeshNamesTargetMap = meshNamesTargetMap.size()-1;
                
                //- Append a default 'false' value to meshNamesToMapToSubset, then
                //  detect if maps to subset should be activated or not
                meshNamesToMapToSubset.append(false);
                label lastIndexOfMeshNamesToMapToSubset = meshNamesToMapToSubset.size()-1;
                
                //- Append an empty list to targetSubsetNames
                targetSubsetNames.append(emptyWordListSecond);
                label lastIndexOfTargetSubsetNames = targetSubsetNames.size()-1; 
                label lastIndexOfSubsetForMeshI = targetSubsetNames[lastIndexOfTargetSubsetNames].size()-1;
                
                meshNamesTargetMap[lastIndexOfMeshNamesTargetMap].append("none");
                meshNamesToMapToSubset[lastIndexOfMeshNamesToMapToSubset] = false;
                targetSubsetNames[lastIndexOfTargetSubsetNames][lastIndexOfSubsetForMeshI].append("none");
            }
            else
            {
                FatalErrorIn("multiCycleEngineTimeEvo.C/getMultiMeshMapInfo")
                    << "No meshes for mapping target have been detected at time " << targetTimeI << " for: " << nl
                    << tab << "Source mesh: name = " << meshesNames[sourceMeshI] << " with sub-regions = " << sourceMeshSubRegions << nl << nl
                    << exit(FatalError);
            }
        }
    }
    
    if(debug)
    {
        Info << nl << "getMultiMeshMapInfo:" << endl;
        Info << "    For the " << meshesNames.size() << " meshes covering the engine cycle, the following mapping targets have been found:" << endl;
                            
        forAll(meshesNames, meshI)
        {
            Info << "    --> " << meshesNames[meshI] << ": target for mapping = " << meshNamesTargetMap[meshI];
            
            if(meshNamesToMapToSubset[meshI])
            {
                Info << " on subsets = " << targetSubsetNames[meshI];
            }
            
            Info << endl;
        }
    }
    
    Info << nl << "List of multi-mesh mapping information: " << endl;
    forAll(meshesNames, meshI)
    {
        Info<< tab << "n." << meshI << " --> name = " << meshesNames[meshI] 
            << " has n." << meshNamesTargetMap[meshI].size() << " target for mapping = '";
        
        forAll(meshNamesTargetMap[meshI], targetI)
        {
            Info << meshNamesTargetMap[meshI][targetI];
            
            if(targetI == (meshNamesTargetMap[meshI].size()-1))
            {
                //- Last item
                Info << "'";
            }
            else
            {   
                Info << " ";
            }
        }
        
        if(meshNamesToMapToSubset[meshI])
        {
            Info << " where:";
            
            forAll(targetSubsetNames[meshI], targetI)
            {
                Info << " target n." << targetI << " on n." << targetSubsetNames[meshI][targetI].size() << " subsets = '";
                
                forAll(targetSubsetNames[meshI][targetI], subsetI)
                {
                    Info << targetSubsetNames[meshI][targetI][subsetI];
                
                    if(subsetI == (targetSubsetNames[meshI][targetI].size()-1))
                    {
                        //- Last item
                        Info << "'";
                    }
                    else
                    {   
                        Info << " ";
                    }
                }
                
                if(targetI == (targetSubsetNames[meshI].size()-1))
                {
                    //- Last item
                }
                else
                {   
                    Info << ",";
                }
            }
        }
        
        Info << endl;
    }
    
    return;
}


void Foam::multiCycleEngineTimeEvo::getMeshTypeStartEndTimes
(
    const scalar& startTime,
    const scalar& endTime,
    const word& casePath,
    const word& meshPrefix,
    DynamicList<word>& meshesNames,
    DynamicList<scalar>& meshesStartTimes,
    DynamicList<scalar>& meshesEndTimes,    
    const bool& checkValidMeshList,
    const bool& debug,
    const word meshDurationFileName
)
{
    //- Get lists of:
    //  1) mesh names
    //  2) mesh start-times
    //  in between startTime and endTime, BELONGING TO THE SAME MESH TYPE (meshPrefix)!
    //
    //  -) If startTime/endTime is in between two consecutive meshes, get the startTime/endTime of that mesh, respectively.
    //  -) If startTime is equal to a mesh start-time, get the startTime of that mesh.
    //  -) If endTime is equal to a mesh start-time, get as endTime the startTime of that mesh.
    //  -) If endTime is > of 1 cycle duration (cycleStartTime_ + cycleDuration_), limit endTime at the 1 cycle duration.
    //
    //  Mehses will be order on the basis of the crank-angle time.
    
    scalar tol = 0.001;
    
    //- Define path for mesh search
    word pathForNextMesh = casePath+"/"; //It must end with "/"
    const char *pathForNextMeshChar = (pathForNextMesh).c_str();
    
    //- Round start/end times
    scalar startTimeRounded = roundScalar(startTime,1);
    scalar endTimeRounded = roundScalar(endTime,1);
        
    //- Reset meshes lists to 0 elements
    meshesNames.clear();
    meshesStartTimes.clear();
    meshesEndTimes.clear();
          
    //- Create list of bad duration meshes
    DynamicList<word> badDurationMeshesNames(0);
    DynamicList<scalar> badDurationMeshesMaxDur(0);
    DynamicList<scalar> badDurationMeshesEndTimes(0);
    
    //- Define mesh prefix                              
    word meshName = meshPrefix;

    //- Define maximum duration of mesh at timeI
    scalar maxGlobalDurationMeshI = -1;
    
    //- Define minimum mesh time below which no mesh 
    //  has to be searched.
    scalar minGlobalMeshTimeVal = (cycleStartTime_-tol);
    
    scalar overallStartTime = startTimeRounded;
    label nIter = 0;
   
    do
    {
        //- Define minimum mesh time below which no mesh 
        //  has to be searched.
        scalar minMeshTimeVal = minGlobalMeshTimeVal;
        
        //- Define maximum duration of mesh at timeI
        scalar maxDurationMeshI = -1;
                
        //- Read validity range of the following mesh
        //  or of the mesh where startTime/endTime
        //  are located.
        #include "readNextTypeIMeshValidityRange.H"
            
        if(meshDirExists)
        {
            //- Update minimum mesh time below which no mesh has to be searched.
            minGlobalMeshTimeVal = lastMeshTimeVal;
            
            //- Update maximum duration of mesh at timeI
            maxGlobalDurationMeshI = maxDurationMeshI;
            
            //- Define mesh at TimeI name and time, after succesful search
            word lastMeshNameTimeI = lastMeshName;
            scalar lastMeshTimeValAtTimeI = lastMeshTimeVal;

            if(lastMeshTimeValAtTimeI < (endTimeRounded-tol))
            {
                //- Store mesh name
                meshesNames.append(lastMeshNameTimeI);
                
                //- Store mesh start-time
                meshesStartTimes.append(lastMeshTimeValAtTimeI);
                
                
                //- Find mesh end-time, namely:
                //  -) for dynamic meshes: start-time of the following 
                //     mesh of same type (check for bad duration);
                //  -) for closed manifold meshes: lowest value between:
                //     -> start-time of the following mesh of same type 
                //     -> max duration
                
                //---> NEXT mesh prefix 
                //     --> It DOES CHANGE with respect to
                //         original "meshName", as we are
                //         looking only at a fixed mesh type.
                
                //---> Define minimum mesh time below which no  
                //     NEXT mesh has to be searched.
                scalar minMeshTimeVal = minGlobalMeshTimeVal;
                
                //---> Define maximum mesh duration of NEXT mesh
                scalar maxDurationMeshI = -1;
                
                //- Read validity range of the following mesh
                //  or of the mesh where startTime/endTime
                //  are located.
                #include "readNextTypeIMeshValidityRange.H"

                
                
                //- Calculate the lowest maximum time of the mesh list generation
                //  If endTime is > of cycleEndTime_ = cycleStartTime_ + cycleDuration_, 
                //  limit endTime at 1 cycle duration.
                scalar minMaxTime = min(endTimeRounded,cycleEndTime_);
                
                scalar actualEndTime = -1;
                
                if(meshName == "case")
                {
                    //- Dynamic mesh
                    
                    if
                    (   
                        meshDirExists
                        &&
                        (lastMeshTimeVal < minMaxTime)
                    )
                    {
                        //- Store mesh end-time as
                        //  NEXT mesh start-time
                        actualEndTime = lastMeshTimeVal;
                    }
                    else
                    {
                        //- In case endTime > of the mesh-time of last existing mesh
                        //  (no more NEXT mesh directories are found)
                        //  or if endTime < than next mesh start-time.
                        actualEndTime = minMaxTime;
                    }
                    
                    meshesEndTimes.append(actualEndTime);
                    
                    
                    //- Check for BAD DURATION meshes.
                    //- Check if last mesh duration is >= detected end time
                    if(checkValidMeshList)
                    {
                        if(!(maxGlobalDurationMeshI > (actualEndTime-tol)))
                        {
                            badDurationMeshesNames.append(lastMeshNameTimeI);
                            badDurationMeshesMaxDur.append(maxGlobalDurationMeshI);
                            badDurationMeshesEndTimes.append(actualEndTime);
                        }
                    }
                }
                else
                {
                    //- Closed manifold (static) mesh
                    
                    if
                    (   
                        meshDirExists
                        &&
                        (lastMeshTimeVal < minMaxTime)
                        &&
                        (lastMeshTimeVal < maxGlobalDurationMeshI)
                    )
                    {
                        //- Store mesh end-time as
                        //  NEXT mesh start-time ONLY if its
                        //  start-time is lower than mesh max duration
                        actualEndTime = lastMeshTimeVal;
                    }
                    else
                    {
                        //- If NEXT mesh does not exist or has a 
                        //  start-time >= of:
                        //  1) mesh max duration or
                        //  2) minMaxTime
                        
                        if(maxGlobalDurationMeshI < minMaxTime)
                        {
                            actualEndTime = maxGlobalDurationMeshI;
                        }
                        else
                        {
                            actualEndTime = minMaxTime;
                        }

                    }
                    
                    meshesEndTimes.append(actualEndTime);
                
                }                                 
            }
            else
            {
                //- Already detected meshes up to endTime: exit!
                             
                break;
            }
        }
        else
        {
            //- No more meshes found! --> Exit!   
            
            break;
        }
        
        nIter++;
        
    }while(nIter < 100000);

    
    if(maxGlobalDurationMeshI < 0)
    {
        Info << nl << tab << tab << "WARNING in multiCycleEngineTimeEvo.C/getMeshTypeStartEndTimes:" << nl
             << tab << tab << "No meshes of type '" << meshName << "' are found inside the engine cycle!" << endl;
    }

    
    //- Raise error if found bad meshes durations and print which are
    //  the meshes to improve.
    label badDurationMeshesSize = badDurationMeshesNames.size();
    
    if
    (
        checkValidMeshList
        &&
        badDurationMeshesSize > 0
    )
    {
        Info<< "--------------------------------" << endl;
        Info << "    BAD DURATION of DYNAMIC MESHES have been found!" << nl << endl;
        forAll(badDurationMeshesNames, meshI)
        {
            Info << "    Bad mesh n." << meshI << ":" << endl;
            Info << "    --> name = " << badDurationMeshesNames[meshI] << endl;
            Info << "    --> max duration = " << badDurationMeshesMaxDur[meshI] << endl;
            Info << "    --> required duration = " << badDurationMeshesEndTimes[meshI] << nl << endl;
        }
        
        FatalErrorIn("multiCycleEngineTimeEvo.C/getMeshTypeStartEndTimes")
            << "Improve previously listed meshes according to the required duration!" << nl << nl
            << exit(FatalError);
    }
    
    Info << nl << "List of start/end times for meshes of type '" << meshPrefix << "': " << endl;
    forAll(meshesNames, meshI)
    {
        Info << tab << "n." << meshI << " --> name = " << meshesNames[meshI] << ", with duration = "<< meshesStartTimes[meshI] << " - " << meshesEndTimes[meshI] << " [CAD]" << endl;
    }    
    
    return;
}


template<class TypeI>
void Foam::multiCycleEngineTimeEvo::readMultiVariableConstInMesh
(
    DynamicList<TypeI>& controlVar,             //e.g.: adjustTimeStepMT_[meshTypeI]
    const fileName& controlVarFileNameToRead,   //e.g.: fileName of 'system/engineControlDict'
    const word& controlVarDictNameToRead,       //e.g.: adjustTimeStep
    const scalar& startTime,                    //- Start time of the simulation
    const scalar& endTime,                      //- End time of the simulation
    const word& meshPrefix,                     //e.g.: "case" or "closedExhaust"
    const DynamicList<word>& meshesNames,
    const DynamicList<scalar>& meshesStartTimes,
    const DynamicList<scalar>& meshesEndTimes,
    const bool& debug
)
{
    scalar tol = 0.001;
    
    //- Reset all DynamicLists to write
    controlVar.clear();        
    
    // * * * * Read variable dictionary and its default value * * * * //
    IFstream controlVarFile(controlVarFileNameToRead);
    dictionary controlVarGlobalDict(controlVarFile);
    dictionary controlVarDict(controlVarGlobalDict.subDict(controlVarDictNameToRead));
    
    //- Default value of TypeI control variable (it MUST be always present)
    TypeI defaultValue(controlVarDict.lookup< TypeI >("defaultValue"));

    //- Time from which the multi-mesh simulation is started
    scalar startTimeDefault = roundScalar(startTime,1,debug);

    //- Time to which the multi-mesh simulation ends
    scalar endTimeDefault = roundScalar(endTime,1,debug);

    //-----> DECIDE IF KEEP THIS OR NOT!! <---------//
    if(!(startTimeDefault < (endTimeDefault+tol)))
    {
        FatalErrorIn("multiCycleEngineTimeEvo.C")
                << "In reading '" << controlVarDictNameToRead << "' entry:" << nl
                << "--> The simulation endTime = " << endTimeDefault << " is NOT GREATER or EQUAL than the simulation startTime = " << startTimeDefault
                << exit(FatalError);
    }
    else
    {
        Info<< "Reading '" << controlVarDictNameToRead << "' entry:" << nl
            << "---> Default value = " << typeToWord(defaultValue) << " from " << startTimeDefault << " to " << endTimeDefault << " [CAD]" << endl;
    }
    
    
    // * * * * Read user modifications to default value * * * * //

    //- Create lists of user-defined values
    DynamicList<TypeI> userDefControlVar(0);
    DynamicList<scalar> userDefStartTimes(0);
    DynamicList<scalar> userDefEndTimes(0);

    //- Append as 1st element the "defaultValue"
    userDefControlVar.append(defaultValue);
    userDefStartTimes.append(startTimeDefault);
    userDefEndTimes.append(endTimeDefault);


    //- Append, if present, ordered list of current mesh type, identified with its "meshPrefix"
    if (controlVarDict.found(meshPrefix))
    {  
        //---> Ordered list of user modifications to default value
        List< Tuple2< TypeI, Tuple2<scalar,scalar> > > userDefModifications(controlVarDict.lookup< List< Tuple2< TypeI, Tuple2<scalar,scalar> > > >(meshPrefix));

        forAll(userDefModifications, valI)
        {
            TypeI userDefControlVarI = userDefModifications[valI].first();        
            scalar userDefStartTimeI = userDefModifications[valI].second().first();       
            scalar userDefEndTimeI = userDefModifications[valI].second().second();
            
            userDefStartTimeI = roundScalar(userDefStartTimeI,1,debug);
            userDefEndTimeI = roundScalar(userDefEndTimeI,1,debug);
            
            if(!(userDefStartTimeI < (userDefEndTimeI+tol)))
            {
                FatalErrorIn("multiCycleEngineTimeEvo.C")
                        << "In reading '" << controlVarDictNameToRead << "' entry:" << nl
                        << "---> For '" << controlVarDictNameToRead
                        << "." << meshPrefix
                        << "." << typeToWord(userDefControlVarI) << "' value:" << nl
                        << "---> The selected endTime = " << userDefEndTimeI << " is NOT GREATER or EQUAL than the selected startTime = " << userDefStartTimeI 
                        << exit(FatalError);
            }
            else
            {
                Info<< "---> For meshes of type '" << meshPrefix 
                    << "' use the value = " << typeToWord(userDefControlVarI) 
                    << " from " << userDefStartTimeI 
                    << " to " << userDefEndTimeI << " [CAD]" << endl;
            }
            
            userDefControlVar.append(userDefControlVarI);
            userDefStartTimes.append(userDefStartTimeI);
            userDefEndTimes.append(userDefEndTimeI);
        }
    }
    
    // * * * * Store read values inside 'controlVar' according to available meshes * * * * //
    
    forAll(meshesNames, meshI)
    {
        //- Initialize with default value
        TypeI actualVarI = userDefControlVar[0];
        
        //- Get meshI start and end times
        scalar startMeshI = meshesStartTimes[meshI];
        //scalar endMeshI = meshesEndTimes[meshI]; //NOT USEFUL now
        
        forAll(userDefControlVar, varI)
        {
            if(varI == 0)
            {
                //- Always set as 1st the default value
                actualVarI = userDefControlVar[varI]; 
            }
            else
            {
                //- Then, set user modifications, according to ordered list
                
                //- Get userDefModificationI start and end times
                scalar startUserDefModI = userDefStartTimes[varI];
                scalar endUserDefModI = userDefEndTimes[varI];
                
                
                //- Copy inside all meshes within selected time-interval
                //  a) INCLUDES the mesh whose startTime is equal to startUserDefModI
                //  b) EXCLUDES the mesh whose startTime is equal to endUserDefModI
                if
                (
                    ((startMeshI+tol) > startUserDefModI)
                    &&
                    (startMeshI < endUserDefModI)
                )
                {
                    actualVarI = userDefControlVar[varI];
                }
            }    
        }
        
        controlVar.append(actualVarI);
    }
    
    if(debug)
    {
        Info << nl << "readMultiVariableConstInMesh:" << endl;
        Info << "    For the " << meshesStartTimes.size() << " meshes with prefix '" << meshPrefix 
             << "' the " << controlVar.size() << " control variables called '"
             << controlVarDictNameToRead << "' will be used as follows:" << endl;
                            
        forAll(meshesStartTimes, meshI)
        {
            Info << "    --> " << meshesStartTimes[meshI] << ", " << typeToWord(controlVar[meshI]) << endl;
        }
    }
    
    return;
}


template<class TypeI>
void Foam::multiCycleEngineTimeEvo::readMultiVariableDynamicInMesh
(
    DynamicList< DynamicList<TypeI> >& controlVar,              //e.g.: timeStepsMT_[meshTypeI]
    DynamicList< DynamicList<scalar> >& controlVarStartTime,    //e.g.: startTimesForTimeSteps_ or startTimesForTimeStepsMT_[closedManI]
    const fileName& controlVarFileNameToRead,                   //e.g.: fileName of 'system/engineControlDict'
    const word& controlVarDictNameToRead,                       //e.g.: deltaT
    const scalar& startTime,                                    //- Start time of the simulation
    const scalar& endTime,                                      //- End time of the simulation
    const word& meshPrefix,                                     //e.g.: "case" or "closedExhaust"
    const DynamicList<word>& meshesNames,
    const DynamicList<scalar>& meshesStartTimes,
    const DynamicList<scalar>& meshesEndTimes,
    const bool& debug
)
{
    scalar tol = 0.001;
    
    //- Reset all DynamicLists to write
    controlVar.clear();
    controlVarStartTime.clear();
    
    // * * * * Read variable dictionary and its default value * * * * //
    IFstream controlVarFile(controlVarFileNameToRead);
    dictionary controlVarGlobalDict(controlVarFile);
    dictionary controlVarDict(controlVarGlobalDict.subDict(controlVarDictNameToRead));
    
    //- Default value of TypeI control variable (it MUST be always present)
    TypeI defaultValue(controlVarDict.lookup< TypeI >("defaultValue"));

    //- Time from which the multi-mesh simulation is started
    scalar startTimeDefault = roundScalar(startTime,1,debug);

    //- Time to which the multi-mesh simulation ends
    scalar endTimeDefault = roundScalar(endTime,1,debug);

    //-----> DECIDE IF KEEP THIS OR NOT!! <---------//
    if(!(startTimeDefault < (endTimeDefault+tol)))
    {
        FatalErrorIn("multiCycleEngineTimeEvo.C")
                << "In reading '" << controlVarDictNameToRead << "' entry:" << nl
                << "--> The simulation endTime = " << endTimeDefault << " is NOT GREATER or EQUAL than the simulation startTime = " << startTimeDefault
                << exit(FatalError);
    }
    else
    {
        Info<< "Reading '" << controlVarDictNameToRead << "' entry:" << nl
            << "---> Default value = " << typeToWord(defaultValue) << " from " << startTimeDefault << " to " << endTimeDefault << " [CAD]" << endl;
    }
    
    
    // * * * * Read user modifications to default value * * * * //

    //- Create lists of user-defined values
    DynamicList<TypeI> userDefControlVar(0);
    DynamicList<scalar> userDefStartTimes(0);
    DynamicList<scalar> userDefEndTimes(0);

    //- Append as 1st element the "defaultValue"
    userDefControlVar.append(defaultValue);
    userDefStartTimes.append(startTimeDefault);
    userDefEndTimes.append(endTimeDefault);


    //- Append, if present, ordered list of current mesh type, identified with its "meshPrefix"
    if (controlVarDict.found(meshPrefix))
    {  
        //---> Ordered list of user modifications to default value
        List< Tuple2< TypeI, Tuple2<scalar,scalar> > > userDefModifications(controlVarDict.lookup< List< Tuple2< TypeI, Tuple2<scalar,scalar> > > >(meshPrefix));

        forAll(userDefModifications, valI)
        {
            TypeI userDefControlVarI = userDefModifications[valI].first();        
            scalar userDefStartTimeI = userDefModifications[valI].second().first();       
            scalar userDefEndTimeI = userDefModifications[valI].second().second();
            
            userDefStartTimeI = roundScalar(userDefStartTimeI,1,debug);
            userDefEndTimeI = roundScalar(userDefEndTimeI,1,debug);
            
            if(!(userDefStartTimeI < userDefEndTimeI))
            {
                FatalErrorIn("multiCycleEngineTimeEvo.C")
                        << "In reading '" << controlVarDictNameToRead << "' entry:" << nl
                        << "---> For '" << controlVarDictNameToRead
                        << "." << meshPrefix
                        << "." << typeToWord(userDefControlVarI) << "' value:" << nl
                        << "---> The selected endTime = " << userDefEndTimeI << " is NOT GREATER than the selected startTime = " << userDefStartTimeI 
                        << exit(FatalError);
            }
            else
            {
                Info<< "---> For meshes of type '" << meshPrefix 
                    << "' use the value = " << typeToWord(userDefControlVarI) 
                    << " from " << userDefStartTimeI 
                    << " to " << userDefEndTimeI << " [CAD]" << endl;
            }
            
            userDefControlVar.append(userDefControlVarI);
            userDefStartTimes.append(userDefStartTimeI);
            userDefEndTimes.append(userDefEndTimeI);
        }
    }
    
    // * * * * Store read values inside 'controlVar' according to available meshes * * * * //
    
    forAll(meshesNames, meshI)
    {
        DynamicList<TypeI> actualVarI(0);
        DynamicList<scalar> actualVarStartTimeI(0);
        
        //- Get meshI start and end times
        scalar startMeshI = meshesStartTimes[meshI];
        scalar endMeshI = meshesEndTimes[meshI];
        
        forAll(userDefControlVar, varI)
        {
            if(varI == 0)
            {
                //- Always set as 1st the default value (list of 1 element)
                //  starting with the meshI start time (list of 1 element)
                actualVarI.append(userDefControlVar[varI]);
                actualVarStartTimeI.append(startMeshI);
            }
            else
            {
                //- Then, overwrite user modifications, according to ordered list
                 
                //- Get userDefModificationI start and end times
                scalar startUserDefModI = userDefStartTimes[varI];
                scalar endUserDefModI = userDefEndTimes[varI];
                
                //- Define dynamic lists in case is needed to store
                //  previous user-modifications
                DynamicList<scalar> prevTimesToStore(0);
                DynamicList<TypeI> prevVarToStore(0);
                TypeI actualValForEndUserTime = defaultValue;

                //- First, handle the userStart vs. meshStart                
                if(startUserDefModI < (startMeshI+tol))
                {
                    //- Case: userStart <= meshStart
                    
                    if(endUserDefModI > startMeshI)
                    {
                        //- Case: userStart <= meshStart AND userEnd > meshStart
                        
                        //- Reset lists to 0 elements, as the value at the
                        //  mesh start will always be from the user preference
                        actualVarI.clear();
                        actualVarStartTimeI.clear();
                    }                   
                }
                else
                {
                    //- Case: userStart > meshStart 
                    
                    if(startUserDefModI < endMeshI)
                    {
                        //- Case: userStart > meshStart AND userStart < meshEnd
                        
                        //- Loop backward inside the previously generated 
                        //  actualVarStartTimeI list, removing all times >= userStart
                        //  from actualVarI and actualVarStartTimeI lists.
                        
                        label indexI = actualVarStartTimeI.size()-1;
                        
                        while (indexI > -1)
                        {
                            scalar prevTimeI = actualVarStartTimeI[indexI];
                            
                            if(prevTimeI > (startUserDefModI-tol))
                            {
                                if(prevTimeI > endUserDefModI)
                                {
                                    //- prevTimeI > endUserDefModI 
                                    //-->  Before removing:
                                    
                                    //- 1) need to store previously active value
                                    //     to be initialized to endUserDefModI
                                    actualValForEndUserTime = actualVarI[indexI-1];
                                    
                                    //- 2) need to store prevTimeI and its related value,
                                    //     to append afterwards
                                    if(prevTimesToStore.size() < 1)
                                    {
                                        prevTimesToStore.append(actualVarStartTimeI[indexI]);
                                        prevVarToStore.append(actualVarI[indexI]);
                                    }
                                    else
                                    {
                                        //- Append value at the beginning of the list
                                        
                                        //- Create new empty list with prevTimeI as 1st element
                                        DynamicList<scalar> timesToStore(0);
                                        DynamicList<TypeI> varToStore(0);
                                        
                                        timesToStore.append(actualVarStartTimeI[indexI]);
                                        varToStore.append(actualVarI[indexI]);
                                        
                                        //- Then append all previously saved prevTimeI
                                        timesToStore.append(prevTimesToStore);
                                        varToStore.append(prevVarToStore);
                                        
                                        
                                        //- Finally, clear and overwrite original lists.
                                        prevTimesToStore.clear();
                                        prevVarToStore.clear();
                                        
                                        prevTimesToStore.append(timesToStore);
                                        prevVarToStore.append(varToStore);
                                    }
                                }
                                
                                //- Case with previous time >= userStart
                                //- Delete entry from lists (which is the last element)
                                scalar prevTimeRemovedI = actualVarStartTimeI.remove();
                                TypeI prevVarRemovedI = actualVarI.remove();
                                
                                if(debug)
                                {
                                    Info << "readMultiVariableDynamicInMesh:" << endl;
                                    Info << "---> For control variable called '" << controlVarDictNameToRead 
                                         << "' removed '" << prevVarRemovedI 
                                         << "' at start-time '" << prevTimeRemovedI
                                         << "' inside mesh with prefix '" << meshPrefix 
                                         << "' at time '" << startMeshI 
                                         << "' because user imposes modifications from '" 
                                         << startUserDefModI << "'" << endl;
                                }
                            }
                            else
                            {
                                break;
                            }
                            
                            indexI--;
                        } 
                    }
                }
                
                
                

                //- Then, append user preferences according to userEnd vs. meshEnd
                if(endUserDefModI > (endMeshI-tol))
                {
                    //- Case: userEnd >= meshEnd
                    
                    if(startUserDefModI < endMeshI)
                    {
                        //- Case: startUser < meshEnd AND userEnd >= meshEnd
                        
                        //- Append the value:
                        actualVarI.append(userDefControlVar[varI]);
                        
                        if(startUserDefModI < (startMeshI+tol))
                        {
                            //- Case: userStart <= meshStart AND userEnd >= meshEnd
                            //- at meshStart: it will last until the simulation end
                            actualVarStartTimeI.append(startMeshI);
                        }
                        else
                        {
                            //- Case: userStart > meshStart AND userEnd >= meshEnd
                            //- at userStart: it will last until the simulation end
                            actualVarStartTimeI.append(startUserDefModI);
                        }
                    }
                }
                else
                {
                    //- Case: userEnd < meshEnd
                    
                    if(endUserDefModI > startMeshI)
                    {
                        //- 1) Append the value:
                        actualVarI.append(userDefControlVar[varI]);
                        
                        if(startUserDefModI < (startMeshI+tol))
                        {
                            //- Case: userStart <= meshStart AND userEnd < meshEnd
                            //- at meshStart
                            actualVarStartTimeI.append(startMeshI);
                        }
                        else
                        {
                            //- Case: userStart > meshStart AND userEnd < meshEnd
                            //- at userStart
                            actualVarStartTimeI.append(startUserDefModI);
                        }
                        
                        if(prevTimesToStore.size() > 0)
                        { 
                            //- prevTimeI > endUserDefModI 
                            
                            //- 2) Append the last previously active value 
                            //     at endUserDefModI.
                            actualVarI.append(actualValForEndUserTime);
                            actualVarStartTimeI.append(endUserDefModI);
                                                   
                            //- 3) Append list of previously stored user-defined 
                            //     end-time greater than endUserDefModI.
                            actualVarI.append(prevVarToStore);
                            actualVarStartTimeI.append(prevTimesToStore);
                        }
                        else
                        {                        
                            //- 2) Append the default value at endUserDefModI: 
                            //     it will last until the simulation end.
                            actualVarI.append(userDefControlVar[0]);
                            actualVarStartTimeI.append(endUserDefModI);
                        }
                    }
                }
            }    
        }
        
        controlVar.append(actualVarI);
        controlVarStartTime.append(actualVarStartTimeI);
    }
    
    if(debug)
    {
        Info << nl << "readMultiVariableDynamicInMesh:" << endl;
        Info << "    For the " << meshesStartTimes.size() << " meshes with prefix '" << meshPrefix 
             << "' the " << controlVar.size() << " lists of control variables called '"
             << controlVarDictNameToRead << "' will be used as follows:" << endl;
                            
        forAll(meshesStartTimes, meshI)
        {
            Info << "    --> " << meshesStartTimes[meshI] << ", " << controlVar[meshI] << " at times " << controlVarStartTime[meshI] << endl;
        }
    }
    
    return;
}


void Foam::multiCycleEngineTimeEvo::calcTimesToWrite //DA SISTEMARE!!!<-----------
(
    DynamicList< DynamicList<scalar> >& timesToWrite,           //e.g.: timeStepValuesToWriteMT_[meshTypeI]
    const fileName& timesToWriteFileNameToRead,                 //e.g.: fileName of 'system/engineControlDict'
    const word& writeIntervalDictNameToRead,                    //e.g.: writeInterval
    const scalar& startTime,                                    //- Start time of the simulation
    const scalar& endTime,                                      //- End time of the simulation
    const word& meshPrefix,                                     //e.g.: "case" or "closedExhaust"
    const DynamicList<word>& meshesNames,
    const DynamicList<scalar>& meshesStartTimes,
    const DynamicList<scalar>& meshesEndTimes,
    const bool& debug
)
{
    scalar tol = 0.001;
    
    //- Reset all DynamicLists to write
    timesToWrite.clear();
    
    // * * * * Read variable dictionary and its default value * * * * //
    IFstream timesToWriteFile(timesToWriteFileNameToRead);
    dictionary timesToWriteGlobalDict(timesToWriteFile);
    dictionary writeIntervalDict(timesToWriteGlobalDict.subDict(writeIntervalDictNameToRead));
    
    //- Default value of write interval (it MUST be always present)
    scalar defaultValue(readScalar(writeIntervalDict.lookup("defaultValue")));

    //- Time from which the multi-mesh simulation is started
    scalar startTimeDefault = roundScalar(startTime,1,debug);

    //- Time to which the multi-mesh simulation ends
    scalar endTimeDefault = roundScalar(endTime,1,debug);

    //-----> DECIDE IF KEEP THIS OR NOT!! <---------//
    if(!(startTimeDefault < (endTimeDefault+tol)))
    {
        FatalErrorIn("multiCycleEngineTimeEvo.C")
                << "In reading '" << writeIntervalDictNameToRead << "' entry:" << nl
                << "--> The simulation endTime = " << endTimeDefault << " is NOT GREATER or EQUAL than the simulation startTime = " << startTimeDefault
                << exit(FatalError);
    }
    else
    {
        Info<< "Reading '" << writeIntervalDictNameToRead << "' entry:" << nl
            << "---> Default value = " << typeToWord(defaultValue) << " from " << startTimeDefault << " to " << endTimeDefault << " [CAD]" << endl;
    }
    
    
    // * * * * Read user modifications to default value * * * * //

    //- Create lists of user-defined values
    DynamicList<scalar> userDefWriteInterval(0);
    DynamicList<scalar> userDefStartTimes(0);
    DynamicList<scalar> userDefEndTimes(0);
    
    //- Append as 1st element the "defaultValue"
    userDefWriteInterval.append(defaultValue);
    userDefStartTimes.append(startTimeDefault);
    userDefEndTimes.append(endTimeDefault);


    //- Append, if present, ordered list of current mesh type, identified with its "meshPrefix"
    if (writeIntervalDict.found(meshPrefix))
    {  
        //---> Ordered list of user modifications to default value
        List< Tuple2< scalar, Tuple2<scalar,scalar> > > userDefModifications(writeIntervalDict.lookup< List< Tuple2< scalar, Tuple2<scalar,scalar> > > >(meshPrefix));

        forAll(userDefModifications, valI)
        {
            scalar userDefWriteIntervalI = userDefModifications[valI].first();        
            scalar userDefStartTimeI = userDefModifications[valI].second().first();       
            scalar userDefEndTimeI = userDefModifications[valI].second().second();
            
            userDefStartTimeI = roundScalar(userDefStartTimeI,1,debug);
            userDefEndTimeI = roundScalar(userDefEndTimeI,1,debug);
            
            if(!(userDefStartTimeI < (userDefEndTimeI+tol)))
            {
                FatalErrorIn("multiCycleEngineTimeEvo.C")
                        << "In reading '" << writeIntervalDictNameToRead << "' entry:" << nl
                        << "---> For '" << writeIntervalDictNameToRead
                        << "." << meshPrefix
                        << "." << typeToWord(userDefWriteIntervalI) << "' value:" << nl
                        << "---> The selected endTime = " << userDefEndTimeI << " is NOT GREATER or EQUAL than the selected startTime = " << userDefStartTimeI 
                        << exit(FatalError);
            }
            else
            {
                Info<< "---> For meshes of type '" << meshPrefix 
                    << "' use the value = " << typeToWord(userDefWriteIntervalI) 
                    << " from " << userDefStartTimeI 
                    << " to " << userDefEndTimeI << " [CAD]" << endl;
            }
            
            userDefWriteInterval.append(userDefWriteIntervalI);
            userDefStartTimes.append(userDefStartTimeI);
            userDefEndTimes.append(userDefEndTimeI);
        }
    }
    
    // * * * * Calculate and store values inside 'timesToWrite' according to available meshes * * * * //
    
    //- Impose start/end times inside 1 cycle.
    //  Always start to calculate times to write from
    //  cycleStartTime!
    scalar startTimeToWrite = cycleStartTime_;
    scalar endTimeToWrite = cycleEndTime_;
    
    
    
    //- 1) Set all times to write to all meshes
    //  according to the "defaultValue" of writeInterval.
    //  This allows to make this mesh type consistent
    //  with other types.
    
    
    // ---> 1.1) Create the times to write list, with default write interval
    
    //- Default write interval
    scalar writeIntDefault = userDefWriteInterval[0];
    
    //- Overall times to write list, with default write interval
    DynamicList<scalar> defaultTimeToWriteList(0);
    
    //- Loop from start to end time of the engine cycle,
    //  jumping startTimeToWrite, but including endTimeToWrite.
    scalar timeToWriteI = startTimeToWrite + writeIntDefault;
    
    while(timeToWriteI < endTimeToWrite)
    { 
        defaultTimeToWriteList.append(timeToWriteI);
        timeToWriteI += writeIntDefault;          
    }
    
    defaultTimeToWriteList.append(endTimeToWrite);
    
    
    // ---> 1.2) Store inside each mesh the corresponding times to write 
    
    forAll(meshesNames, meshI)
    {
        DynamicList<scalar> timeToWriteMeshI(0);
               
        //- Get meshI start and end times
        scalar startMeshI = meshesStartTimes[meshI];
        scalar endMeshI = meshesEndTimes[meshI];
        
        forAll(defaultTimeToWriteList, timeI)
        {
            scalar localTimeToWrite = defaultTimeToWriteList[timeI];
            
            if
            (
                (localTimeToWrite > (startMeshI-tol))
                &&
                (localTimeToWrite < (endMeshI+tol))
            )
            {
                timeToWriteMeshI.append(localTimeToWrite);
            }
        }
        
        timesToWrite.append(timeToWriteMeshI);
    }



    //- 2) To each mesh, overwrite user modifications 
    //     according to ordered list.
       
    forAll(userDefWriteInterval, varI)
    {
        //- Jump default value
        if(varI != 0)
        {
            //- Get userDefModificationI start and end times
            scalar startUserDefModI = userDefStartTimes[varI];
            scalar endUserDefModI = userDefEndTimes[varI];
            
            
            //- a) Create the times to write list, according to
            //     user-defined write interval inside the 
            //     user-defined time interval.
            
            DynamicList<scalar> timeToWriteListVarI(0);
            
            scalar writeIntI = userDefWriteInterval[varI];
            
            //- Loop from userStart to userEnd times,
            //  including both times as writing times.
            timeToWriteListVarI.append(startUserDefModI);
            scalar timeToWriteVarI = startUserDefModI + writeIntI;
            
            while(timeToWriteVarI < endUserDefModI)
            { 
                timeToWriteListVarI.append(timeToWriteVarI);
                timeToWriteVarI += writeIntI;          
            }
            
            if(endUserDefModI > startUserDefModI)
            {
                //- Append userEnd time only
                //  if is greater than userStart time.
                timeToWriteListVarI.append(endUserDefModI);
            }
            
            
            
            //- b) Store inside each mesh the corresponding times to write.
            
            forAll(meshesNames, meshI)
            {
                //- Get meshI start and end times
                scalar startMeshI = meshesStartTimes[meshI];
                scalar endMeshI = meshesEndTimes[meshI];

                    
                //- First, clean the portions of previously generated
                //  timesToWrite[meshI], to accomodate the user preferences
                //  in between userStart and userEnd.          
                if(startUserDefModI < (startMeshI+tol))
                {
                    //- Case: userStart <= meshStart
                    
                    //- Loop from start to end inside the previously generated 
                    //  timesToWrite[meshI] list, removing all times <= userEnd.
                    
                    label sizeListI = timesToWrite[meshI].size();
                    
                    while (sizeListI > 0)
                    {
                        scalar firstTime = timesToWrite[meshI][0];
                        
                        if(firstTime < (endUserDefModI+tol))
                        {
                            //- First time to write is <= userEnd
                            //- Delete entry from the list (which is the first element).
                            //  Afterwards, check again the new first element.
                            
                            //---> Create a backup list from next index
                            DynamicList<scalar> backupListI(0);
                            
                            forAll(timesToWrite[meshI], timeBakI)
                            {
                                if(timeBakI > 0)
                                {
                                    backupListI.append(timesToWrite[meshI][timeBakI]);
                                }
                            }
                            
                            //---> Overwrite original list with backup list
                            timesToWrite[meshI].clear();
                            
                            forAll(backupListI, timeBakI)
                            {
                                timesToWrite[meshI].append(backupListI[timeBakI]);
                            }
                            
                            //---> Update original list size
                            label sizeListIOld = sizeListI;
                            sizeListI = timesToWrite[meshI].size();
                            
                            if(!(sizeListI < sizeListIOld))
                            {
                                FatalErrorIn("multiCycleEngineTimeEvo.C/calcTimesToWrite")
                                    << "    New sizeListI = " << sizeListI
                                    << " is NOT LOWER than previous sizeListIOld = " << sizeListIOld
                                    << exit(FatalError);
                            }
                            
                            if(debug)
                            {
                                Info << "calcTimesToWrite:" << endl;
                                Info << "---> Removed the following time to write '" << firstTime 
                                     << "' inside mesh with prefix '" << meshPrefix 
                                     << "' at time '" << startMeshI 
                                     << "' because user imposes modifications from '" 
                                     << startUserDefModI << "' to '" << endUserDefModI << "'" << endl;
                            }
                        }
                        else
                        {
                            break;
                        }
                    }                      
                }
                else
                {
                    //- Case: userStart > meshStart 
                    
                    if(endUserDefModI > (endMeshI-tol))
                    {
                        //- Case: userEnd >= meshEnd
                        //- Start looking from meshEnd
                        label indexI = timesToWrite[meshI].size()-1;
                        
                        //- Loop backward inside the previously generated 
                        //  timesToWrite[meshI] list, removing all times that are >= userStart               
                        while (indexI > -1)
                        {
                            scalar prevTimeI = timesToWrite[meshI][indexI];
                            
                            if(prevTimeI > (startUserDefModI-tol))
                            {
                                //- Case with previous time >= userStart
                                //- Delete entry from lists (which is the last element)
                                scalar prevTimeRemovedI = timesToWrite[meshI].remove();
                                
                                if(debug)
                                {
                                    Info << "calcTimesToWrite:" << endl;
                                    Info << "---> Removed the following time to write '" << prevTimeRemovedI 
                                         << "' inside mesh with prefix '" << meshPrefix 
                                         << "' at time '" << startMeshI 
                                         << "' because user imposes modifications from '" 
                                         << startUserDefModI << "' to '" << endUserDefModI << "'" << endl;
                                }
                            }
                            else
                            {
                                break;
                            }
                            
                            indexI--;
                        } 
                    }
                    else
                    {
                        //- Case: userEnd < meshEnd
                        //- Compress the list from userStart to userEnd.
                        label interrLabel = 0;
                        label lastValLabel = timesToWrite[meshI].size()-1;
                        
                        label maxIter = 5000;
                        label iterI = 0;
                        
                        while(interrLabel < lastValLabel)
                        {
                            interrLabel = 0;
                            lastValLabel = timesToWrite[meshI].size()-1;
                            
                            forAll(timesToWrite[meshI], elmI)
                            {
                                if
                                (
                                    timesToWrite[meshI][elmI] > (startUserDefModI-tol)
                                    &&
                                    timesToWrite[meshI][elmI] < (endUserDefModI+tol)
                                )
                                {
                                    //- Delete value at elmI position keeping others elements (if present)
                                    //  and compressing the list afterwards.
                                    //---> Create two backups of the list
                                    DynamicList<scalar> backupListIBefore(0);
                                    DynamicList<scalar> backupListIAfter(0);
                                    
                                    forAll(timesToWrite[meshI], timeBakI)
                                    {
                                        //- Jump backup of timesToWrite[meshI][elmI]
                                        if(timeBakI < elmI)
                                        {
                                            backupListIBefore.append(timesToWrite[meshI][timeBakI]);
                                        }
                                        else
                                        {
                                            if(timeBakI > elmI)
                                            {
                                                backupListIAfter.append(timesToWrite[meshI][timeBakI]);
                                            }
                                        }
                                    }
                                    
                                    label backupListIBeforeSize = backupListIBefore.size();
                                    label backupListIAfterSize = backupListIAfter.size();
                                    
                                    //---> Overwrite original list only with
                                    //     the two backups of the list
                                    timesToWrite[meshI].clear();
                                    
                                    //- 1st backup list
                                    if(backupListIBeforeSize > 0)
                                    {
                                        forAll(backupListIBefore, timeBakI)
                                        {
                                            timesToWrite[meshI].append(backupListIBefore[timeBakI]);
                                        }
                                    }
                                    
                                    //- 2nd backup list
                                    if(backupListIAfterSize > 0)
                                    {
                                        forAll(backupListIAfter, timeBakI)
                                        {
                                            timesToWrite[meshI].append(backupListIAfter[timeBakI]);
                                        }
                                    }
                                    
                                    if(debug)
                                    {
                                        Info << "calcTimesToWrite:" << endl;
                                        Info << "---> Removed the following time to write '" << timesToWrite[meshI][elmI] 
                                             << "' inside mesh with prefix '" << meshPrefix 
                                             << "' at time '" << startMeshI 
                                             << "' because user imposes modifications from '" 
                                             << startUserDefModI << "' to '" << endUserDefModI << "'" << endl;
                                    }
                                    
                                    break;
                                }
                                
                                interrLabel++;
                            }
                            
                            if(iterI > maxIter)
                            {
                                FatalErrorIn("multiCycleEngineTimeEvo.C/calcTimesToWrite")
                                    << "    Error in erasing times to write with mesh prefix '" << meshPrefix
                                    << "' with: " << nl
                                    << "    meshStartTime = " << startMeshI << nl
                                    << "    meshEndTime = " << endMeshI << nl
                                    << "    userModificationStartTime = " << startUserDefModI << nl
                                    << "    userModificationEndTime = " << endUserDefModI << nl
                                    << exit(FatalError);
                            }
                            
                            iterI++;
                        }
                    }
                }
                
                
                //- Then, append user preferences according to userStart and userEnd
                forAll(timeToWriteListVarI, timeI)
                {   
                    //- Local time to write value
                    scalar localUserTimeToWrite = timeToWriteListVarI[timeI];
                    
                    if
                    (
                        (localUserTimeToWrite > (startMeshI-tol))
                        &&
                        (localUserTimeToWrite < (endMeshI+tol))
                    )
                    {
                        label sizeListToModify = timesToWrite[meshI].size();
                        
                        if(sizeListToModify > 0)
                        {
                            //- If timesToWrite[meshI] has elements:
                            
                            forAll(timesToWrite[meshI], elmI)
                            {
                                if(localUserTimeToWrite < timesToWrite[meshI][elmI])
                                {
                                    //- Insert value at elmI position:
                                    //  -) keeping previous elements (if present) at their position;
                                    //  -) shifting next elements afterwards.
                                    //---> Create two backups of the list
                                    DynamicList<scalar> backupListIBefore(0);
                                    DynamicList<scalar> backupListIAfter(0);
                                    
                                    forAll(timesToWrite[meshI], timeBakI)
                                    {
                                        if(timeBakI < elmI)
                                        {
                                            backupListIBefore.append(timesToWrite[meshI][timeBakI]);
                                        }
                                        else
                                        {
                                            backupListIAfter.append(timesToWrite[meshI][timeBakI]);
                                        }
                                    }
                                    
                                    label backupListIBeforeSize = backupListIBefore.size();
                                    label backupListIAfterSize = backupListIAfter.size();
                                    
                                    //---> Overwrite original list with
                                    //     the new element and the two backups of the list
                                    timesToWrite[meshI].clear();
                                    
                                    //- 1st backup list
                                    if(backupListIBeforeSize > 0)
                                    {
                                        forAll(backupListIBefore, timeBakI)
                                        {
                                            timesToWrite[meshI].append(backupListIBefore[timeBakI]);
                                        }
                                    }
                                    
                                    //- Add the element
                                    timesToWrite[meshI].append(localUserTimeToWrite);
                                    
                                    //- 2nd backup list
                                    if(backupListIAfterSize > 0)
                                    {
                                        forAll(backupListIAfter, timeBakI)
                                        {
                                            timesToWrite[meshI].append(backupListIAfter[timeBakI]);
                                        }
                                    }
                                    
                                    break;
                                }
                                
                                if(elmI == (sizeListToModify-1))
                                {
                                    //- Looped over the whole list without exiting.
                                    //- Hence, value must be appended at the end.
                                    timesToWrite[meshI].append(localUserTimeToWrite);
                                }
                            }
                            
                        }
                        else
                        {  
                            //- If timesToWrite[meshI] is empty, append the value.
                            timesToWrite[meshI].append(localUserTimeToWrite);
                        }
                    }
                }
            }
        }
    }

    if(debug)
    {
        Info << nl << "calcTimesToWrite:" << endl;
        Info << "    For the " << meshesStartTimes.size() << " meshes with prefix '" << meshPrefix 
             << "' the " << timesToWrite.size() << " lists of times to write will be as follows:" << endl;
                            
        forAll(meshesStartTimes, meshI)
        {
            Info << "    --> " << meshesStartTimes[meshI] << ", " << timesToWrite[meshI] << endl;
        }
    }
    
    return;
}


void Foam::multiCycleEngineTimeEvo::updateCurCycleIdentifiers
(
    const label& curCycleNow
)
{
    curCycle_ = curCycleNow;
    curCyclePrefixPath_ = cycleIPrefixPath_+typeToWord(curCycle_);
    
    Info << "Updated curCycle identifiers: " << nl
         << tab << "number = " << curCycle_ << nl
         << tab << "path = '" << curCyclePrefixPath_ << "'" << endl;
    
    return;
}


void Foam::multiCycleEngineTimeEvo::initDynamicLists()
{
    //- Initialize the dynamic lists with 0 values, down to single elements
    
    DynamicList<word> emptyWordList(0);
    DynamicList<scalar> emptyScalarList(0);
    DynamicList<bool> emptyBoolList(0);
    
    DynamicList< DynamicList<scalar> > emptyScalarListSecond(0);
    emptyScalarListSecond.append(emptyScalarList);
    
    //- Control variables for each mesh type
    forAll(meshTypesPrefix_, meshTypeI)
    {
        meshNamesMT_.append(emptyWordList);
        startTimesMT_.append(emptyScalarList);
        endTimesMT_.append(emptyScalarList);
        
        //multipleTimeStepsMT_.append(emptyBoolList);        
        timeStepsMT_.append(emptyScalarListSecond);
        startTimesForTimeStepsMT_.append(emptyScalarListSecond);
        //writeIntervalsForTimeStepsMT_.append(emptyScalarListSecond);
        
        adjustTimeStepMT_.append(emptyBoolList);
        maxCoMT_.append(emptyScalarList);
        maxDeltaTMT_.append(emptyScalarList);
        maxDiMT_.append(emptyScalarList);
        //writeIntervalForAdjustMT_.append(emptyScalarList);
        
        //timeStepListMT_.append(emptyBoolList);
        timeStepValuesToWriteMT_.append(emptyScalarListSecond);
    }

    Info << "Initialized DynamicLists of control variables for each mesh type." << endl;
    
    return;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::multiCycleEngineTimeEvo::multiCycleEngineTimeEvo
(
    const dictionary multiCycleDict,
    const word& name,
    const fileName& rootPath,
    const fileName& caseName,
    const fileName& systemName,
    const fileName& constantName,
    const fileName& dictName
)
:
    crankConRod(name, rootPath, caseName, systemName, constantName, dictName),
    
    cycleDuration_(720.0),
    engineControlDictFileName_(rootPath/caseName+"/system/engineControlDict"),
    
    nTotCycles_(readLabel(multiCycleDict.lookup("nTotCycles"))),   
    cycleStartTime_(readScalar(multiCycleDict.lookup("cycleStartTime"))),
    cycleEndTime_(cycleStartTime_ + cycleDuration_),    
    startTime_(readScalar(multiCycleDict.lookup("startTime"))),
    endTime_(multiCycleDict.lookupOrDefault<scalar>("endTime",-1.0)),
    readEndTime_(multiCycleDict.found("endTime")), 
    nCycleStartTime_(multiCycleDict.lookupOrDefault<label>("nCycleStartTime",0)),
    nCycleEndTime_(multiCycleDict.lookupOrDefault<label>("nCycleEndTime",(nTotCycles_-1))),    
       
    //--> Global mesh lists
    nMeshes_(0),
    meshNames_(0),
    meshNamesPrefix_(0),
    startTimes_(0),
    endTimes_(0),
    meshNamesTargetMap_(0),
    meshNamesToMapToSubset_(0),
    targetSubsetNames_(0),
    
    //--> Dynamic and closed manifolds meshes
    meshTypesPrefix_(3),
    meshNamesMT_(0),
    startTimesMT_(0),
    endTimesMT_(0),
    
    multipleTimeStepsMT_(0),
    timeStepsMT_(0),
    startTimesForTimeStepsMT_(0),
    writeIntervalsForTimeStepsMT_(0),
    
    adjustTimeStepMT_(0),
    maxCoMT_(0),
    maxDeltaTMT_(0),
    maxDiMT_(0),
    writeIntervalForAdjustMT_(0),
    
    timeStepListMT_(0),
    timeStepValuesToWriteMT_(0),
    
    //--> Dictionary names
    
    adjustTimeStepMTDict_("adjustTimeStep"),
    maxCoMTDict_("maxCo"),
    maxDeltaTMTDict_("maxDeltaT"),
    maxDiMTDict_("maxDi"),
            
    timeStepsMTDictRead_("deltaT"),
    writeIntervalsMTDictRead_("writeInterval"),
    
    multipleTimeStepsMTDictWrite_("multipleTimeSteps"),
    startTimesForTimeStepsMTDictWrite_("startTimes"),
    timeStepsMTDictWrite_("timeSteps"),
    writeIntervalsForTimeStepsMTDictWrite_("writeIntervals"),
    
    timeStepListMTDictWrite_("timeStepList"),
    timeStepValuesToWriteMTDictWrite_("timeStepValues"),
    
    meshPrefixPath_("meshEngineCycle"),
    cycleIPrefixPath_("cycle_"),
    curCyclePrefixPath_(cycleIPrefixPath_),
    
    curTheta_(startTime_),
    curCycle_(nCycleStartTime_)
{
    Info<< "--------------------------------" << endl;
    
    scalar tol = 0.001;

    //- Read engine cycle type
    if(multiCycleDict.found("engineCycleType"))
    {
        word cycleType(multiCycleDict.lookup("engineCycleType"));
        
        if(cycleType == "fourStroke")
        {
            cycleDuration_ = 720.0;
            
            Info << "    A 4-stroke engine cycle type is selected. Cycle duration = " << cycleDuration_ << " [CAD]" << endl;
        }
        else if(cycleType == "twoStroke")
        {
            cycleDuration_ = 360.0;
            
            Info << "    A 2-stroke engine cycle type is selected. Cycle duration = " << cycleDuration_ << " [CAD]" << endl;
        }
        else
        {
            FatalErrorIn("multiCycleEngineTimeEvo.C") << endl
                << "The engine cycle of type '" << cycleType << "' is NOT available!" << endl
                << "Please specify one of the following 'engineCycleType' inside 'system/engineControlDict' dictionary:" << endl
                << "    'fourStroke' --> 4-stroke engine cycle" << endl
                << "    'twoStroke' --> 2-stroke engine cycle type" << endl
                << exit(FatalError);
        }
    }
    else
    {
        FatalErrorIn("multiCycleEngineTimeEvo.C") << endl
                << "NOT FOUND 'engineCycleType' entry inside 'system/engineControlDict' dictionary!" << endl
                << "Please specify one of the following 'engineCycleType' inside 'system/engineControlDict' dictionary:" << endl
                << "    'fourStroke' --> 4-stroke engine cycle" << endl
                << "    'twoStroke' --> 2-stroke engine cycle type" << endl
                << exit(FatalError);    
    }
    
    
    //- Handle: non-feasible cycles number
    if(nTotCycles_ < 1)
    {
        FatalErrorIn("multiCycleEngineTimeEvo.C") << endl
                << "In dictionary 'system/engineControlDict' specified a total number of cycles 'nTotCycles = " << nTotCycles_<< "' which is < 1." << nl
                << "Please specify 'nTotCycles' EQUAL or GREATER than 1." << endl 
                << exit(FatalError);
    }
    
    //- Handle non-feasible cycle n. at startTime
    if
    (
        (nCycleStartTime_ < 0)
        ||
        (nCycleStartTime_ >= nTotCycles_)
    )
    {
        FatalErrorIn("multiCycleEngineTimeEvo.C") << endl
                << "In dictionary 'system/engineControlDict' specified a cycle number for the startTime 'nCycleStartTime = " << nCycleStartTime_<< "' which is out of boundaries." << nl
                << "Please specify 0 <= 'nCycleStartTime' < (nTotCycles - 1)." << endl 
                << exit(FatalError);
    }
    
    
    //- Round cycle start times and init end times
    cycleStartTime_ = roundScalar(cycleStartTime_,1);
    cycleEndTime_ = roundScalar(cycleEndTime_,1);
    startTime_ = roundScalar(startTime_,1);
    
    
    //- Handle "startTime" value
    if(!(startTime_ > (cycleStartTime_ - tol)))
    {
        FatalErrorIn("multiCycleEngineTimeEvo.C") << endl
        << "In dictionary " << multiCycleDict.name() << nl
        << "specified a 'startTime' LOWER than 'cycleStartTime' = " << cycleStartTime_ << "" << nl
        << "Please specify:" << nl
        << "    startTime >= cycleStartTime" << endl 
        << exit(FatalError);
    }
    else
    {
        if(!(startTime_ < cycleEndTime_))
        {
            FatalErrorIn("multiCycleEngineTimeEvo.C") << endl
            << "In dictionary " << multiCycleDict.name() << nl
            << "specified a 'startTime' GREATER or EQUAL to 'cycleEndTime' = " << cycleEndTime_ << "" << nl
            << "Please specify:" << nl
            << "    startTime < cycleEndTime" << endl 
            << exit(FatalError);
        }
    }
    
        
    
    //- Handle "endTime" value
    if(!readEndTime_)
    {
        //- Handle: default "endTime" value
        
        endTime_ = cycleEndTime_;
    }
    else
    {
        //- Handle: user-specified "endTime" value
        
        if(!(endTime_ > startTime_))
        {
            if(!(nCycleEndTime_ > nCycleStartTime_))
            {
                FatalErrorIn("multiCycleEngineTimeEvo.C") << endl
                << "In dictionary " << multiCycleDict.name() << nl
                << "specified an 'endTime' LOWER or EQUAL to 'startTime' = " << startTime_ 
                << " with 'nCycleStartTime' = " << nCycleStartTime_ 
                << " NOT GREATER than 'nCycleEndTime' = " << nCycleEndTime_ << nl
                << "Please specify:" << nl
                << "    startTime < endTime <= cycleEndTime" << endl 
                << exit(FatalError);
            }
        }
        else
        {
            if(endTime_ > cycleEndTime_)
            {
                FatalErrorIn("multiCycleEngineTimeEvo.C") << endl
                << "In dictionary " << multiCycleDict.name() << nl
                << "specified an 'endTime' GREATER than 'cycleEndTime' = " << cycleEndTime_ << "" << nl << nl
                << "1) If ENTIRE cycle:" << nl
                << "    mesh generation" << nl 
                << "    OR" << nl 
                << "    simulation" << nl 
                << "please REMOVE 'endTime' entry from " << multiCycleDict.name() << nl << nl
                << "2) If partial operations on a cycle, please specify:" << nl
                << "    startTime < endTime <= cycleEndTime" << endl 
                << exit(FatalError);
            }
        }
    }
    
    //- Round cycle end times
    endTime_ = roundScalar(endTime_,1);
    
    
    
    //- Handle non-feasible cycle n. at endTime
    if
    (
        (nCycleEndTime_ < nCycleStartTime_)
        ||
        (nCycleEndTime_ >= nTotCycles_)
    )
    {
        FatalErrorIn("multiCycleEngineTimeEvo.C") << endl
                << "In dictionary 'system/engineControlDict' specified a cycle number for the endTime 'nCycleEndTime = " << nCycleEndTime_<< "' which is out of boundaries." << nl
                << "Please specify nCycleStartTime <= 'nCycleEndTime' < (nTotCycles - 1)." << endl 
                << exit(FatalError);
    }
       
    
    //- Set curCyclePrefixPath
    curCyclePrefixPath_ += typeToWord(curCycle_);
    
    
   
    
    
    //- Print useful info
    Info<< "--------------------------------" << endl;
    Info<< tab << "Engine cycle start/end times:" << nl << endl;
    Info<< tab << "Cycle startTime: " << cycleStartTime_ << endl;
    Info<< tab << "Cycle endTime: " << cycleEndTime_ << endl;
    Info<< tab << "Operations startTime: " << startTime_ << " at cycle n." << nCycleStartTime_ << endl;
    Info<< tab << "Operations endTime: " << endTime_ << " at cycle n." << nCycleEndTime_ << endl;
    Info<< "--------------------------------" << endl;
    
    
    
    //- Control variables for dynamic and closed manifolds meshes
    
    //- Initialize list of prefix of allowed mesh types
    meshTypesPrefix_[0] = "case";
    meshTypesPrefix_[1] = "closedExhaust";
    meshTypesPrefix_[2] = "closedIntake";
    
    //- Create the DynamicLists initialization with 0 elements
    initDynamicLists();
    
    //---> OTHER VARIABLES INITIALIZED by "setCurrCycleSimulationFeatures(...)" function,
    //     called only when a simulation is started.   
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


void Foam::multiCycleEngineTimeEvo::setCurrCycleSimulationFeatures
(
    const scalar& startTimeCycleI,
    const scalar& endTimeCycleI,
    const label& curCycleNow,
    const bool& checkValidMeshList,
    const bool& test,
    const bool& debug,
    const word meshDurationFileName,
    const word meshSubRegionsFileName
)
{
    Info << "--------------------------------" << endl;
    Info << tab << "Start updating simluation features of current cycle!" << nl << endl;
    
    //- Create a backup of previous detected mesh names
        DynamicList< DynamicList<word> > meshNamesMTBAK(meshNamesMT_);
    
    //- Create a backup of previously saved variables
    //  which need to be written into dictionaries of all meshes
    
        //- 1) adjustTimeStep
        DynamicList< DynamicList<bool> > adjustTimeStepMTBAK(adjustTimeStepMT_); 
            
        //- 2) maxCo
        DynamicList< DynamicList<scalar> > maxCoMTBAK(maxCoMT_);
            
        //- 3) maxDeltaT
        DynamicList< DynamicList<scalar> > maxDeltaTMTBAK(maxDeltaTMT_);
            
        //- 4) maxDi
        DynamicList< DynamicList<scalar> > maxDiMTBAK(maxDiMT_);
            
        //- 5) multipleTimeSteps
        DynamicList< DynamicList<bool> > multipleTimeStepsMTBAK(multipleTimeStepsMT_);
            
        //- 6) startTimes
        DynamicList< DynamicList< DynamicList<scalar> > > startTimesForTimeStepsMTBAK(startTimesForTimeStepsMT_);
            
        //- 7) timeSteps
        DynamicList< DynamicList< DynamicList<scalar> > > timeStepsMTBAK(timeStepsMT_);
            
        //- 8) writeIntervals
        DynamicList< DynamicList< DynamicList<scalar> > > writeIntervalsForTimeStepsMTBAK(writeIntervalsForTimeStepsMT_);
            
        //- 9) timeStepList
        DynamicList< DynamicList<bool> > timeStepListMTBAK(timeStepListMT_);
            
        //- 10) timeStepValues
        DynamicList< DynamicList< DynamicList<scalar> > > timeStepValuesToWriteMTBAK(timeStepValuesToWriteMT_);
            
        //- 11) startTime
        DynamicList< DynamicList<scalar> > startTimesMTBAK(startTimesMT_);
                        
        //- 12) endTime
        DynamicList< DynamicList<scalar> > endTimesMTBAK(endTimesMT_);
            
        //- 13) writeInterval
        DynamicList< DynamicList<scalar> > writeIntervalForAdjustMTBAK(writeIntervalForAdjustMT_);

    
    //- Check if variables that need to be written
    //  needed to be compared to previously saved variables.
    //  (e.g. At simulation start and when a new cycle
    //  is started, no check is needed and all variables
    //  need to be written)
    bool checkDiff = false;
    
    label prevInitMeshTypes = multipleTimeStepsMT_.size();
    
    if
    (
        (prevInitMeshTypes > 0)
        &&
        (curCycle_ == curCycleNow)
    )
    {
        Info << "Only modified variables will be written, as:" << nl
             << "---> Current cycle has not changed: prevCycle = " << curCycle_ 
             << " and curCycle = " << curCycleNow << nl
             << "---> A previous initialization of meshes is available:"
             << " prevInitializedMeshTypes = " << prevInitMeshTypes << nl << endl;
                    
        checkDiff = true;
    }   
    
       
    //- Update curCycle identifiers
    updateCurCycleIdentifiers(curCycleNow);
    
    //- Clean DynamicLists created in loop
    multipleTimeStepsMT_.clear();
    writeIntervalsForTimeStepsMT_.clear();
    timeStepListMT_.clear();
    writeIntervalForAdjustMT_.clear();
   
    //- Loop over mesh types (MT)
    forAll(meshTypesPrefix_, meshTypeI)
    {
        word meshTypePrefixI = meshTypesPrefix_[meshTypeI];
      
        //- Get start-end times of all meshes of this type
        getMeshTypeStartEndTimes
        (
            startTimeCycleI,
            endTimeCycleI,
            curCyclePrefixPath_,
            meshTypePrefixI,
            meshNamesMT_[meshTypeI],
            startTimesMT_[meshTypeI],
            endTimesMT_[meshTypeI],
            checkValidMeshList,
            debug,
            meshDurationFileName
        );
       
        //- Initialise all variables that will be constant inside
        //  each mesh of this type
        
            //- adjustTimeStep --> adjustTimeStepMT_
            readMultiVariableConstInMesh
            (
                adjustTimeStepMT_[meshTypeI],
                engineControlDictFileName_,
                adjustTimeStepMTDict_,
                startTimeCycleI,
                endTimeCycleI,
                meshTypePrefixI,
                meshNamesMT_[meshTypeI],
                startTimesMT_[meshTypeI],
                endTimesMT_[meshTypeI],
                debug
            );
           
            //- maxCo --> maxCoMT_
            readMultiVariableConstInMesh
            (
                maxCoMT_[meshTypeI],
                engineControlDictFileName_,
                maxCoMTDict_,
                startTimeCycleI,
                endTimeCycleI,
                meshTypePrefixI,
                meshNamesMT_[meshTypeI],
                startTimesMT_[meshTypeI],
                endTimesMT_[meshTypeI],
                debug
            );
            
            //- maxDeltaT --> maxDeltaTMT_
            readMultiVariableConstInMesh
            (
                maxDeltaTMT_[meshTypeI],
                engineControlDictFileName_,
                maxDeltaTMTDict_,
                startTimeCycleI,
                endTimeCycleI,
                meshTypePrefixI,
                meshNamesMT_[meshTypeI],
                startTimesMT_[meshTypeI],
                endTimesMT_[meshTypeI],
                debug
            );
            
            //- maxDi --> maxDiMT_
            readMultiVariableConstInMesh
            (
                maxDiMT_[meshTypeI],
                engineControlDictFileName_,
                maxDiMTDict_,
                startTimeCycleI,
                endTimeCycleI,
                meshTypePrefixI,
                meshNamesMT_[meshTypeI],
                startTimesMT_[meshTypeI],
                endTimesMT_[meshTypeI],
                debug
            );
            
        //- Initialise all variables that can change inside
        //  each mesh of this type
        
            //- deltaT --> timeStepsMT_
            readMultiVariableDynamicInMesh
            (
                timeStepsMT_[meshTypeI],
                startTimesForTimeStepsMT_[meshTypeI],
                engineControlDictFileName_,
                timeStepsMTDictRead_,
                startTimeCycleI,
                endTimeCycleI,
                meshTypePrefixI,
                meshNamesMT_[meshTypeI],
                startTimesMT_[meshTypeI],
                endTimesMT_[meshTypeI],
                debug
            );
            
            //- writeInterval --> timeStepValuesToWriteMT_ 
            calcTimesToWrite
            (
                timeStepValuesToWriteMT_[meshTypeI],
                engineControlDictFileName_,
                writeIntervalsMTDictRead_,
                startTimeCycleI,
                endTimeCycleI,
                meshTypePrefixI,
                meshNamesMT_[meshTypeI],
                startTimesMT_[meshTypeI],
                endTimesMT_[meshTypeI],
                debug
            );
            
            
        //- Initialise all variables that will be constant inside
        //  each mesh and depends on the previously read variables
        
            //- multipleTimeSteps --> multipleTimeStepsMT_
            //
            //  It must be initialized as OPPOSITE bool value
            //  of adjustTimeStep (the time-step if is variable
            //  it cannot be imposed!)
            Info<< "Setting 'multipleTimeSteps' entry as opposite of previously read 'adjustTimeStep' option"  << endl;
            
            DynamicList<bool> oppositeToAdjTS(0);
            
            forAll(adjustTimeStepMT_[meshTypeI], valI)
            {
                bool adjustTimeStepValI = adjustTimeStepMT_[meshTypeI][valI];
                bool oppositeToValI = adjustTimeStepValI;
                
                if(adjustTimeStepValI)
                {
                    oppositeToValI = false;
                }
                else
                {
                    oppositeToValI = true;
                }
                
                oppositeToAdjTS.append(oppositeToValI);
            }
            
            multipleTimeStepsMT_.append(oppositeToAdjTS);

            Info<< "---> For meshes of type '" << meshTypePrefixI 
                    << "' n." << multipleTimeStepsMT_[meshTypeI].size()
                    << " initializations will be performed"
                    << " (temporary list size = " << multipleTimeStepsMT_.size() << ")" << endl;
                    
            
            //- writeIntervals --> writeIntervalsForTimeStepsMT_
            //
            //  The writeIntervals related to the multipleTimeSteps
            //  option MUST BE DISABLED (hence, imposed to a very high
            //  value) because write-intervals are controlled with
            //  the dictionary entry "timeStepValues"
            Info<< "Setting 'writeIntervals' with extremely high values, to disable this option"  << endl;
            
            DynamicList< DynamicList<scalar> > imposedHighWriteInt(0);
            
            forAll(timeStepsMT_[meshTypeI], meshI)
            {
                DynamicList<scalar> imposedHighWriteIntMeshI(0);
                
                forAll(timeStepsMT_[meshTypeI][meshI], valI)
                {
                    scalar highVal = 1000;
                    
                    imposedHighWriteIntMeshI.append(highVal);
                }
                
                imposedHighWriteInt.append(imposedHighWriteIntMeshI);
            }
            
            writeIntervalsForTimeStepsMT_.append(imposedHighWriteInt);

            Info<< "---> For meshes of type '" << meshTypePrefixI 
                    << "' n." << writeIntervalsForTimeStepsMT_[meshTypeI].size()
                    << " initializations will be performed"
                    << " (temporary list size = " << writeIntervalsForTimeStepsMT_.size() << ")" << endl;
            
           
            //- writeInterval --> writeIntervalForAdjustMT_
            //
            //  The writeInterval related to the adjustTimeStep
            //  option MUST BE DISABLED (hence, imposed to a very high
            //  value) because write-intervals are controlled with
            //  the dictionary entry "timeStepValues"
            Info<< "Setting 'writeInterval' with an extremely high value, to disable this option"  << endl;
            
            DynamicList<scalar> imposedHighWriteIntForAdjTS(0);
            
            forAll(maxCoMT_[meshTypeI], meshI)
            {
                scalar highVal = 1000;
                
                imposedHighWriteIntForAdjTS.append(highVal);
            }
            
            writeIntervalForAdjustMT_.append(imposedHighWriteIntForAdjTS);

            Info<< "---> For meshes of type '" << meshTypePrefixI 
                    << "' n." << writeIntervalForAdjustMT_[meshTypeI].size()
                    << " initializations will be performed"
                    << " (temporary list size = " << writeIntervalForAdjustMT_.size() << ")" << endl;
           
            
            //- timeStepList --> timeStepListMT_
            //
            //  It muste be initialized ALWAY TRUE because
            //  the times to write are always calculated from
            //  the time-step imposed by the user.
            Info<< "Setting 'timeStepList' always true, because times to write are automatically defined"
                << " with respect to previously read 'writeInterval' entry"  << endl;
            
            DynamicList<bool> allTrueList(0);
            
            forAll(adjustTimeStepMT_[meshTypeI], valI)
            {
                allTrueList.append(true);
            }
            
            timeStepListMT_.append(allTrueList);

            Info<< "---> For meshes of type '" << meshTypePrefixI 
                    << "' n." << timeStepListMT_[meshTypeI].size()
                    << " initializations will be performed"
                    << " (temporary list size = " << timeStepListMT_.size() << ")" << endl;
            
            
            
            
        //- Write all variables into dictionaries of all meshes of meshTypeI 

        //--- Check if list of meshes of typeI is identical to previous detected one.
        //    If not, rewrite everything.
        
        //--- a) Same length
        label oldMeshNamesLength = meshNamesMTBAK[meshTypeI].size();
        label newMeshNamesLength = meshNamesMT_[meshTypeI].size();
        
        if(newMeshNamesLength == oldMeshNamesLength)
        {
            //--- b) Same names
            forAll(meshNamesMT_[meshTypeI], meshI)
            {
                word oldMeshName = meshNamesMTBAK[meshTypeI][meshI];
                word newMeshName = meshNamesMT_[meshTypeI][meshI];
        
                if(newMeshName != oldMeshName)
                {
                    if(checkDiff)
                    {
                        Info << nl << "---> For meshes of type '" << meshTypePrefixI 
                             << "' detected a mesh called '" << newMeshName << "' which is DIFFERENT from previous '" 
                             << oldMeshName << "' name." << nl
                             << tab << " All variables will be RE-WRITTEN inside all meshes dictionaries!" << nl << endl;
                              
                        checkDiff = false;
                    }
                    
                    break;
                }
            }
        }
        else
        {
            if(checkDiff)
            {                
                Info << nl << "---> The n. of detected meshes of type '" << meshTypePrefixI 
                     << "' is " << newMeshNamesLength << ", which is DIFFERENT from previous n." 
                     << oldMeshNamesLength << " of meshes." << nl
                     << tab << " All variables will be RE-WRITTEN inside all meshes dictionaries!" << nl << endl;
                   
                checkDiff = false;
            }
        }
        
        
        
        //--- Write
        forAll(meshNamesMT_[meshTypeI], meshI)
        {
            //- a) controlDict
            fileName fileToEdit = curCyclePrefixPath_+"/"+meshNamesMT_[meshTypeI][meshI]+"/system/controlDict";
            
            //- 1) adjustTimeStep
            fileName entryName = "adjustTimeStep";
            fileName newEntryVal = typeToWord(adjustTimeStepMT_[meshTypeI][meshI]);
            bool writeEntry = true;
            
            if(checkDiff)
            {
                fileName oldEntryVal = typeToWord(adjustTimeStepMTBAK[meshTypeI][meshI]);
                
                if(newEntryVal == oldEntryVal)
                {
                    writeEntry = false;
                }  
            }
                        
            if(writeEntry)
            {
                setEntryToDict
                (
                    fileToEdit,
                    entryName,
                    newEntryVal,
                    test,
                    debug
                );
            }
            
            //- 2) maxCo
            entryName = "maxCo";
            newEntryVal = typeToWord(maxCoMT_[meshTypeI][meshI]);
            writeEntry = true;
            
            if(checkDiff)
            {
                fileName oldEntryVal = typeToWord(maxCoMTBAK[meshTypeI][meshI]);
                
                if(newEntryVal == oldEntryVal)
                {
                    writeEntry = false;
                }  
            }
                        
            if(writeEntry)
            {
                setEntryToDict
                (
                    fileToEdit,
                    entryName,
                    newEntryVal,
                    test,
                    debug
                );
            }
            
            //- 3) maxDeltaT
            entryName = "maxDeltaT";
            newEntryVal = typeToWord(maxDeltaTMT_[meshTypeI][meshI]);
            writeEntry = true;
            
            if(checkDiff)
            {
                fileName oldEntryVal = typeToWord(maxDeltaTMTBAK[meshTypeI][meshI]);
                
                if(newEntryVal == oldEntryVal)
                {
                    writeEntry = false;
                }  
            }
                        
            if(writeEntry)
            {
                setEntryToDict
                (
                    fileToEdit,
                    entryName,
                    newEntryVal,
                    test,
                    debug
                );
            }
            
            //- 4) maxDi
            entryName = "maxDi";
            newEntryVal = typeToWord(maxDiMT_[meshTypeI][meshI]);
            writeEntry = true;
            
            if(checkDiff)
            {
                fileName oldEntryVal = typeToWord(maxDiMTBAK[meshTypeI][meshI]);
                
                if(newEntryVal == oldEntryVal)
                {
                    writeEntry = false;
                }  
            }
                        
            if(writeEntry)
            {
                setEntryToDict
                (
                    fileToEdit,
                    entryName,
                    newEntryVal,
                    test,
                    debug
                );
            }
            
            //- 5) multipleTimeSteps
            entryName = "multipleTimeSteps";
            newEntryVal = typeToWord(multipleTimeStepsMT_[meshTypeI][meshI]);
            writeEntry = true;
            
            if(checkDiff)
            {
                fileName oldEntryVal = typeToWord(multipleTimeStepsMTBAK[meshTypeI][meshI]);
                
                if(newEntryVal == oldEntryVal)
                {
                    writeEntry = false;
                }  
            }
                        
            if(writeEntry)
            {
                setEntryToDict
                (
                    fileToEdit,
                    entryName,
                    newEntryVal,
                    test,
                    debug
                );
            }
            
            //- 6) startTimes
            entryName = "startTimes";
            newEntryVal = typeListToWord(startTimesForTimeStepsMT_[meshTypeI][meshI]);
            writeEntry = true;
            
            if(checkDiff)
            {
                fileName oldEntryVal = typeListToWord(startTimesForTimeStepsMTBAK[meshTypeI][meshI]);
                
                if(newEntryVal == oldEntryVal)
                {
                    writeEntry = false;
                }  
            }
                        
            if(writeEntry)
            {
                setEntryToDict
                (
                    fileToEdit,
                    entryName,
                    newEntryVal,
                    test,
                    debug
                );
            }
            
            //- 7) timeSteps
            entryName = "timeSteps";
            newEntryVal = typeListToWord(timeStepsMT_[meshTypeI][meshI]);
            writeEntry = true;
            
            if(checkDiff)
            {
                fileName oldEntryVal = typeListToWord(timeStepsMTBAK[meshTypeI][meshI]);
                
                if(newEntryVal == oldEntryVal)
                {
                    writeEntry = false;
                }  
            }
                        
            if(writeEntry)
            {
                setEntryToDict
                (
                    fileToEdit,
                    entryName,
                    newEntryVal,
                    test,
                    debug
                );
            }
            
            //- 8) writeIntervals
            entryName = "writeIntervals";
            newEntryVal = typeListToWord(writeIntervalsForTimeStepsMT_[meshTypeI][meshI]);
            writeEntry = true;
            
            if(checkDiff)
            {
                fileName oldEntryVal = typeListToWord(writeIntervalsForTimeStepsMTBAK[meshTypeI][meshI]);
                
                if(newEntryVal == oldEntryVal)
                {
                    writeEntry = false;
                }  
            }
                        
            if(writeEntry)
            {
                setEntryToDict
                (
                    fileToEdit,
                    entryName,
                    newEntryVal,
                    test,
                    debug
                );
            }
            
            //- 9) timeStepList
            entryName = "timeStepList";
            newEntryVal = typeToWord(timeStepListMT_[meshTypeI][meshI]);
            writeEntry = true;
            
            if(checkDiff)
            {
                fileName oldEntryVal = typeToWord(timeStepListMTBAK[meshTypeI][meshI]);
                
                if(newEntryVal == oldEntryVal)
                {
                    writeEntry = false;
                }  
            }
                        
            if(writeEntry)
            {
                setEntryToDict
                (
                    fileToEdit,
                    entryName,
                    newEntryVal,
                    test,
                    debug
                );
            }
            
            //- 10) timeStepValues
            entryName = "timeStepValues";
            newEntryVal = typeListToWord(timeStepValuesToWriteMT_[meshTypeI][meshI]);
            writeEntry = true;
            
            if(checkDiff)
            {
                fileName oldEntryVal = typeListToWord(timeStepValuesToWriteMTBAK[meshTypeI][meshI]);
                
                if(newEntryVal == oldEntryVal)
                {
                    writeEntry = false;
                }  
            }
                        
            if(writeEntry)
            {
                setEntryToDict
                (
                    fileToEdit,
                    entryName,
                    newEntryVal,
                    test,
                    debug
                );
            }
            
            //- 11) startTime
            entryName = "startTime";
            newEntryVal = typeToWord(startTimesMT_[meshTypeI][meshI]);
            writeEntry = true;
            
            if(checkDiff)
            {
                fileName oldEntryVal = typeToWord(startTimesMTBAK[meshTypeI][meshI]);
                
                if(newEntryVal == oldEntryVal)
                {
                    writeEntry = false;
                }  
            }
                        
            if(writeEntry)
            {
                setEntryToDict
                (
                    fileToEdit,
                    entryName,
                    newEntryVal,
                    test,
                    debug
                );
            }
                  
            //- 12) endTime
            entryName = "endTime";
            newEntryVal = typeToWord(endTimesMT_[meshTypeI][meshI]);
            writeEntry = true;
            
            if(checkDiff)
            {
                fileName oldEntryVal = typeToWord(endTimesMTBAK[meshTypeI][meshI]);
                
                if(newEntryVal == oldEntryVal)
                {
                    writeEntry = false;
                }  
            }
                        
            if(writeEntry)
            {
                setEntryToDict
                (
                    fileToEdit,
                    entryName,
                    newEntryVal,
                    test,
                    debug
                );
            }
            
            //- 13) writeInterval
            entryName = "writeInterval";
            newEntryVal = typeToWord(writeIntervalForAdjustMT_[meshTypeI][meshI]);
            writeEntry = true;
            
            if(checkDiff)
            {
                fileName oldEntryVal = typeToWord(writeIntervalForAdjustMTBAK[meshTypeI][meshI]);
                
                if(newEntryVal == oldEntryVal)
                {
                    writeEntry = false;
                }  
            }
                        
            if(writeEntry)
            {
                setEntryToDict
                (
                    fileToEdit,
                    entryName,
                    newEntryVal,
                    test,
                    debug
                );
            }
        }
    }
    
    
    
    //- Initialise global mesh list variables
    
    getMultiMeshStartEndTimes
    (
        startTimeCycleI,
        endTimeCycleI,
        curCyclePrefixPath_,
        meshNames_,
        meshNamesPrefix_,
        startTimes_,
        endTimes_,  
        checkValidMeshList,
        debug,
        meshDurationFileName
    );
    
    getMultiMeshMapInfo
    (
        curCyclePrefixPath_,
        meshNamesPrefix_,
        meshNames_,
        endTimes_,
        meshNamesTargetMap_,            
        meshNamesToMapToSubset_,
        targetSubsetNames_,             
        checkValidMeshList,
        debug,
        meshDurationFileName,
        meshSubRegionsFileName
    );
    
    //- Update total meshes size
    nMeshes_ = meshNames_.size();
        
    Info << nl << tab << "End updating simluation features of current cycle!" << endl;
    Info << "--------------------------------" << endl;
}


void Foam::multiCycleEngineTimeEvo::setCurrCyclePostProcessingFeatures
(
    const scalar& startTimeCycleI,
    const scalar& endTimeCycleI,
    const label& curCycleNow,
    const bool& checkValidMeshList,
    const bool& test,
    const bool& debug,
    const word meshDurationFileName,
    const word meshSubRegionsFileName
)
{
    Info << "--------------------------------" << endl;
    Info << tab << "Start updating post-processing features of current cycle!" << nl << endl;
        
    //- Update curCycle identifiers
    updateCurCycleIdentifiers(curCycleNow);
    
    //- Clean DynamicLists created in loop
    multipleTimeStepsMT_.clear();
    writeIntervalsForTimeStepsMT_.clear();
    timeStepListMT_.clear();
    writeIntervalForAdjustMT_.clear();
   
    //- Loop over mesh types (MT)
    forAll(meshTypesPrefix_, meshTypeI)
    {
        word meshTypePrefixI = meshTypesPrefix_[meshTypeI];
      
        //- Get start-end times of all meshes of this type
        getMeshTypeStartEndTimes
        (
            startTimeCycleI,
            endTimeCycleI,
            curCyclePrefixPath_,
            meshTypePrefixI,
            meshNamesMT_[meshTypeI],
            startTimesMT_[meshTypeI],
            endTimesMT_[meshTypeI],
            checkValidMeshList,
            debug,
            meshDurationFileName
        );
    }
    
    
    
    //- Initialise global mesh list variables
    
    getMultiMeshStartEndTimes
    (
        startTimeCycleI,
        endTimeCycleI,
        curCyclePrefixPath_,
        meshNames_,
        meshNamesPrefix_,
        startTimes_,
        endTimes_,  
        checkValidMeshList,
        debug,
        meshDurationFileName
    );
    
    //- Update total meshes size
    nMeshes_ = meshNames_.size();
        
    Info << nl << tab << "End updating post-processing features of current cycle!" << endl;
    Info << "--------------------------------" << endl;
}


void Foam::multiCycleEngineTimeEvo::getPreviousMeshType
(
    const scalar& timeI,
    const word& casePath,
    const word& meshPrefix,
    bool& foundPrevMesh,
    word& prevMeshName,
    scalar& prevMeshStartTime,
    scalar& prevMeshMaxDuration,
    scalar& prevMeshEndTime,
    const bool& debug,
    const word meshDurationFileName
)
{   
    scalar tol = 0.001;
    foundPrevMesh = false;
    
    //- Define path for mesh search
    word pathForPrevMesh = casePath+"/"; //It must end with "/"
    const char *pathForPrevMeshChar = (pathForPrevMesh).c_str();
    
    word pathForNextMesh = casePath+"/"; //It must end with "/"
    const char *pathForNextMeshChar = (pathForNextMesh).c_str();

    //- Store prefix of typeI mesh                       
    word meshName = meshPrefix;
    
    //- Define maximum mesh time above which no mesh 
    //  has to be searched.
    scalar maxMeshTimeVal = timeI;
    
    //- Define maximum mesh duration
    scalar maxDurationMeshI = -1;
    
    //- Read validity range of the previous mesh
    //  of meshTypeI with respect to maxMeshTimeVal. 
    #include "readPrevTypeIMeshValidityRange.H"

    if(meshDirExists)
    {
        foundPrevMesh = true;
        
        //- Update previous mesh name
        prevMeshName = lastMeshName;
        
        //- Update previous mesh start-time
        prevMeshStartTime = lastMeshTimeVal;
        
        //- Update previous mesh max duration validity
        prevMeshMaxDuration = maxDurationMeshI;
        
        //- Get mesh end-time
        {
            //- Find mesh end-time, namely:
            //  -) for dynamic meshes: start-time of the following 
            //     mesh of same type (check for bad duration);
            //  -) for closed manifold meshes: lowest value between:
            //     -> start-time of the following mesh of same type 
            //     -> max duration
            
            //---> NEXT mesh prefix                      
            word meshName = meshPrefix;
            
            //---> Define minimum mesh time below which no  
            //     NEXT mesh has to be searched.
            scalar minMeshTimeVal = prevMeshStartTime;            
            scalar overallStartTime = prevMeshStartTime;
            
            //---> Define maximum mesh duration of NEXT mesh
            scalar maxDurationMeshI = -1;
            
            //- Read validity range of the NEXT mesh
            //  of meshTypeI with respect to minMeshTimeVal. 
            #include "readNextTypeIMeshValidityRange.H"
            
            //- Calculate the lowest maximum time of the mesh
            //  If endTime is > of cycleEndTime_ = cycleStartTime_ + cycleDuration_, 
            //  limit endTime at 1 cycle duration.
            scalar minMaxTime = min(timeI,cycleEndTime_);
            
            scalar actualEndTime = -1;
                
            if(meshName == "case")
            {
                //- Dynamic mesh
                
                if(lastMeshTimeVal < minMaxTime)
                {
                    //- Store mesh end-time as
                    //  NEXT mesh start-time
                    actualEndTime = lastMeshTimeVal;
                }
                else
                {
                    //- In case endTime > of the mesh-time of last existing mesh
                    //  (no more NEXT mesh directories are found)
                    //  or if endTime < than next mesh start-time.
                    actualEndTime = minMaxTime;
                }
            }
            else
            {
                //- Closed manifold (static) mesh
                
                if
                (   
                    (lastMeshTimeVal < minMaxTime)
                    &&
                    (lastMeshTimeVal < prevMeshMaxDuration)
                )
                {
                    //- Store mesh end-time as
                    //  NEXT mesh start-time ONLY if its
                    //  start-time is lower than mesh max duration
                    actualEndTime = lastMeshTimeVal;
                }
                else
                {
                    //- If NEXT mesh does not exist or has a 
                    //  start-time >= of:
                    //  1) mesh max duration or
                    //  2) minMaxTime
                    
                    if(prevMeshMaxDuration < minMaxTime)
                    {
                        actualEndTime = prevMeshMaxDuration;
                    }
                    else
                    {
                        actualEndTime = minMaxTime;
                    }

                } 
            }
            
            prevMeshEndTime = actualEndTime;        
        }
    }
    else
    {
        Info << "--> NOT FOUND previous mesh of type '" << meshPrefix << "' before time = " << timeI << " [CAD]" << endl;
    }
    
    return;
}


Foam::word Foam::multiCycleEngineTimeEvo::readDynamicMeshApproachForMeshI
(
    const fileName& dynMeshFileNameToRead,
    const word& dynMeshDictNameToRead,
    const scalar& meshTime,
    const word& meshPrefix,
    const bool& debug
)
{
    word dynamicMeshApproachForMeshI = "none";
    scalar tol = 0.001;
    
    // * * * * Read dynamic mesh dictionary and its default value * * * * //
    IFstream dynMeshFile(dynMeshFileNameToRead);
    dictionary dynMeshGlobalDict(dynMeshFile);
    dictionary dynMeshDict(dynMeshGlobalDict.subDict(dynMeshDictNameToRead));
    
    //- Default value of dynamic mesh (it MUST be always present)
    word defaultValue(dynMeshDict.lookup<word>("defaultValue"));

    //- Default start-end time for which the default
    //  dynamic mesh value is valid
    scalar startTimeDefault = meshTime;
    scalar endTimeDefault = meshTime;

    // * * * * Read user modifications to default value * * * * //

    //- Create lists of user-defined values
    DynamicList<word> userDefControlVar(0);
    DynamicList<scalar> userDefStartTimes(0);
    DynamicList<scalar> userDefEndTimes(0);

    //- Append as 1st element the "defaultValue"
    userDefControlVar.append(defaultValue);
    userDefStartTimes.append(startTimeDefault);
    userDefEndTimes.append(endTimeDefault);


    //- Append, if present, ordered list of current mesh type, identified with its "meshPrefix"
    if (dynMeshDict.found(meshPrefix))
    {  
        //---> Ordered list of user modifications to default value
        List< Tuple2< word, Tuple2<scalar,scalar> > > userDefModifications(dynMeshDict.lookup< List< Tuple2< word, Tuple2<scalar,scalar> > > >(meshPrefix));

        forAll(userDefModifications, valI)
        {
            word userDefControlVarI = userDefModifications[valI].first();        
            scalar userDefStartTimeI = userDefModifications[valI].second().first();       
            scalar userDefEndTimeI = userDefModifications[valI].second().second();
            
            userDefStartTimeI = roundScalar(userDefStartTimeI,1,debug);
            userDefEndTimeI = roundScalar(userDefEndTimeI,1,debug);
            
            if(!(userDefStartTimeI < (userDefEndTimeI+tol)))
            {
                FatalErrorIn("multiCycleEngineTimeEvo.C")
                        << "In reading '" << dynMeshDictNameToRead << "' entry:" << nl
                        << "---> For '" << dynMeshDictNameToRead
                        << "." << meshPrefix
                        << "." << userDefControlVarI << "' entry:" << nl
                        << "---> The selected endTime = " << userDefEndTimeI << " is NOT GREATER or EQUAL than the selected startTime = " << userDefStartTimeI 
                        << exit(FatalError);
            }
            else
            {
                Info<< "---> For meshes of type '" << meshPrefix 
                    << "' use the approach = " << userDefControlVarI
                    << " from " << userDefStartTimeI 
                    << " to " << userDefEndTimeI << " [CAD]" << endl;
            }
            
            userDefControlVar.append(userDefControlVarI);
            userDefStartTimes.append(userDefStartTimeI);
            userDefEndTimes.append(userDefEndTimeI);
        }
    }
    
    // * * * * Overwrite dynamicMeshApproachForMeshI value according to read user preferences * * * * //

    //- Initialize with default value
    word actualDynMeshApproach = userDefControlVar[0];
    
    forAll(userDefControlVar, varI)
    {
        if(varI == 0)
        {
            //- Always set as 1st the default value
            actualDynMeshApproach = userDefControlVar[varI]; 
        }
        else
        {
            //- Then, set user modifications, according to ordered list
            
            //- Get userDefModificationI start and end times
            scalar startUserDefModI = userDefStartTimes[varI];
            scalar endUserDefModI = userDefEndTimes[varI];
            
            
            //- Detect for all meshes within selected time-interval
            //  a) INCLUDES the mesh whose meshTime is equal to startUserDefModI
            //  b) EXCLUDES the mesh whose meshTime is equal to endUserDefModI
            if
            (
                ((meshTime+tol) > startUserDefModI)
                &&
                (meshTime < endUserDefModI)
            )
            {
                actualDynMeshApproach = userDefControlVar[varI];
            }
        }    
    }
    
    dynamicMeshApproachForMeshI = actualDynMeshApproach;
    
    if(debug)
    {
        Info << nl << "readDynamicMeshApproachForMeshI:" << endl;
        Info << "    For the mesh at time " << meshTime << " [CAD] with prefix '" << meshPrefix 
             << "' the dynamic mesh approach called '" << dynamicMeshApproachForMeshI << "' will be used!" << endl;
    }
    
    return dynamicMeshApproachForMeshI;
}

//SONO QUI!!---->The output should be: e.g.: "143.7" inside "case (130.2 143.7 150);" (next time inside dynamic list of scalar for a specific mexh type)
Foam::scalar Foam::multiCycleEngineTimeEvo::readUserImposedNextTimeForMeshGen
(
    const fileName& timeForMeshGenFileNameToRead,   //e.g.: fileName of 'system/engineControlDict'
    const word& timeForMeshGenDictNameToRead,       //e.g.: forceMeshGeneration
    const scalar& meshTime,                         //- Current time of mesh generation --> needed to detect next imposed time for mesh generation
    const word& meshPrefix,                         //e.g.: "case" or "closedExhaust"
    const bool& debug
)
{
    scalar timeForMeshGen = -1.0;
    scalar tol = 0.001;
    
    // * * * * Read variable dictionary and its default value * * * * //
    IFstream timeForMeshGenFile(timeForMeshGenFileNameToRead);
    dictionary timeForMeshGenGlobalDict(timeForMeshGenFile);
    
    //- Read, if present, the sub-dictionary of imposed mesh generation
    if(timeForMeshGenGlobalDict.found(timeForMeshGenDictNameToRead))
    {    
        dictionary timeForMeshGenDict(timeForMeshGenGlobalDict.subDict(timeForMeshGenDictNameToRead));
            
        // * * * * Read user-imposed time for current mesh type where next mesh is forced to be created * * * * //

        //- Read, if present, for current mesh type, identified with its "meshPrefix"
        if (timeForMeshGenDict.found(meshPrefix))
        {  
            //---> List of user-imposed times for mesh generation
            List<scalar> userImposedTimes(timeForMeshGenDict.lookup< List<scalar> >(meshPrefix));

            //- Get the first value after meshTime
            scalar minDelayFromMeshTime = GREAT;
            
            forAll(userImposedTimes, valI)
            {
                scalar userDefTimeForMeshGenI = roundScalar(userImposedTimes[valI],1,debug);
                
                //- Raise error if values <= 0 are specified by the user
                if(userDefTimeForMeshGenI < tol)
                {
                    FatalErrorIn("multiCycleEngineTimeEvo.C")
                            << "In reading '" << timeForMeshGenDictNameToRead << "' entry:" << nl
                            << "---> For '" << timeForMeshGenDictNameToRead
                            << "." << meshPrefix << "' mesh type:" << nl
                            << "---> The value = " << typeToWord(userDefTimeForMeshGenI) << " is NOT GREATER than 0. Values lower or equal to 0 are not allowed!"
                            << exit(FatalError);
                }
                
                if(userDefTimeForMeshGenI > meshTime)
                {
                    //- Calculate delay between the detected time and the mesh time
                    scalar delayFromMeshTimeI = userDefTimeForMeshGenI - meshTime;
                    delayFromMeshTimeI = roundScalar(delayFromMeshTimeI,1,debug);
                    
                    //- Store the detected time only if minimum distance from mesh time
                    //  (Avoid to store already allocated times - case of equal times inserted in list)
                    if((delayFromMeshTimeI+tol) < minDelayFromMeshTime)
                    {
                        minDelayFromMeshTime = delayFromMeshTimeI;
                        timeForMeshGen = userDefTimeForMeshGenI;
                    }
                }
            }
        }
    }
    
    if(debug)
    {
        if(timeForMeshGenGlobalDict.found(timeForMeshGenDictNameToRead))
        {
            dictionary timeForMeshGenDict(timeForMeshGenGlobalDict.subDict(timeForMeshGenDictNameToRead));
            
            if (timeForMeshGenDict.found(meshPrefix))
            {
                Info << nl << "readUserImposedNextTimeForMeshGen:" << endl;
                Info << tab << "For the meshes with prefix '" << meshPrefix 
                     << "' after current meshTime = " << meshTime << " [CAD] '"
                     << "' the mesh will be surely generated at " << timeForMeshGen 
                     << " [CAD], as imposed by the user." << endl;
            }
            else
            {
                Info << nl << "readUserImposedNextTimeForMeshGen:" << endl;
                Info << tab << "For the meshes with prefix '" << meshPrefix 
                     << "' no specified times for imposed mesh generation are detected inside '"
                     << timeForMeshGenDictNameToRead << "' sub-dictionary. The value = " << timeForMeshGen
                     << "' will be provided as output." << endl;
            }
        }
        else
        {
            Info << nl << "readUserImposedNextTimeForMeshGen:" << endl;
            Info << tab << "No sub-dictionary called '" << timeForMeshGenDictNameToRead 
                 << "' is available inside '" << timeForMeshGenFileNameToRead
                 << "' dictionary. The value = " << timeForMeshGen
                 << "' will be provided as output." << endl;
        }
    }
    
    return timeForMeshGen;
}


//- CHECK FOLLOWING FUNCTIONS! ------>

bool Foam::multiCycleEngineTimeEvo::run()
{

    if(curCycle_ < nTotCycles_)
    {
        return true;
    }
    else
    {
        return false;
    }
}

void Foam::multiCycleEngineTimeEvo::update
(
    const scalar& deltaT
)
{
    curTheta_ += deltaT;
}

//- CHECK FOLLOWING FUNCTIONS! <------

Foam::scalar Foam::multiCycleEngineTimeEvo::roundScalar
(
    const scalar& x, 
    const label& placesAfterComma,
    const bool& funcDebug
)
{
    scalar multiplier = ::pow(10.0, placesAfterComma);

    scalar y = round(x * multiplier) / multiplier;

    if(funcDebug)
    {
        Info<< "--------------------------------" << endl;
        Info<< "    Scalar: " << x << endl;
        Info<< "    Rounded to " << placesAfterComma << " places after comma to" << endl;
        Info<< "    Scalar: " << y << endl;
        Info<< "--------------------------------" << endl;
    }
            
    return y;
}


int Foam::multiCycleEngineTimeEvo::systemc
(
    const std::string& command, 
    const bool& funcDebug, 
    const bool& writeOnly
)
{
    if(funcDebug)
    {
        Info<< "cmd: " << command << endl;
    }
    
    if(writeOnly)
    {
        return 1;
    }

    int res = -1;

    res = Foam::system(command);

    return res;
}


Foam::label Foam::multiCycleEngineTimeEvo::runCommand
(
    const std::string& cmd, 
    const bool& writeOnly,
    bool verbose
)
{

    if(writeOnly)
    {
        Info << "Running: " << cmd << endl;
        return 0;
    }
    else
    {
        if(verbose)
        {
            Info << "Running: " << cmd << endl;
        }
        
        label kk = Foam::system(cmd);
        return kk;
    }
}


bool Foam::multiCycleEngineTimeEvo::dirExist
(
    const word& dirName
)
{
    struct stat statbuf;

    string dirNameString(dirName);

    if (stat(dirNameString.c_str(), &statbuf) != -1)
    {
        if (S_ISDIR(statbuf.st_mode))
        {
            return true;
        }
        else
        {
            return false;
        }
    }
    else
    {
        return false;
    }

    return true;
}


bool Foam::multiCycleEngineTimeEvo::emptyFile
(
    std::ifstream& pFile
)
{
    return pFile.peek() == std::ifstream::traits_type::eof();
}


bool Foam::multiCycleEngineTimeEvo::fileExist
(
    string fileName,
    bool verbose
)
{   
    struct stat   buffer;
    
    if(verbose)
    {
        Info << "fileName str = " << fileName.c_str() << endl;
    }
    
    return (stat (fileName.c_str(), &buffer) == 0);
}


bool Foam::multiCycleEngineTimeEvo::identicalFiles
(
    const word& filePathA, 
    const word& filePathB, 
    const word& basicFolderPath, 
    const bool& test,
    const bool& funcDebug
)
{
    //- Run "diff" command and print the output on a file
    string cmd = "diff "+filePathA;
    cmd += " "+filePathB;
    cmd += " > "+basicFolderPath+"/filesDiff";
    if(funcDebug)
    {
        Info << "cmd = " << cmd << endl;
    }
    systemc(cmd,funcDebug,test);
      
    //- Open the file and check if no differences are detected
    std::ifstream fileOut(basicFolderPath+"/filesDiff");
    bool isEmptyFile = emptyFile(fileOut);
    
    if(isEmptyFile)
    {
        Info << "    ---> Compared files are identical!" << nl << endl;
    }
    else
    {
        Info << "    ---> Compared files are different!" << nl << endl;
    }
    
    //- Remove the written output file
    cmd = "rm -rf "+basicFolderPath+"/filesDiff";
    if(funcDebug)
    {
        Info << "cmd = " << cmd << endl;
    }
    systemc(cmd,funcDebug,test);
    
    return isEmptyFile;
}


Foam::scalar Foam::multiCycleEngineTimeEvo::degToRad
(
    const scalar deg
) 
{
    return Foam::constant::mathematical::pi*deg/180.0;
}


void Foam::multiCycleEngineTimeEvo::setEntryToDict
(
    const fileName& fileToEditPath,
    const fileName& entryToEdit,
    const fileName& newEntry,
    const bool& test,
    bool funcDebug
)
{   
    string setEntry = "foamDictionary ";
    setEntry += fileToEditPath;
    setEntry += " -entry \""+entryToEdit+"\"";
    setEntry += " -set \""+newEntry+"\"";
    
    if (!funcDebug)
    {
        setEntry += " > log.setEntryToDict";
    }
    
    Info << "cmd = " << setEntry << endl;
    systemc(setEntry, funcDebug, test);

    if (!funcDebug)
    {
        string cleanLog = "rm -rf log.setEntryToDict";
        Info << "cmd = " << cleanLog << endl;
        systemc(cleanLog, funcDebug, test);
    }
    
	return;    
}


void Foam::multiCycleEngineTimeEvo::removeEntryFromDict
(
    const fileName& fileToEditPath,
    const fileName& entryToEdit,
    const bool& test,
    bool funcDebug
)
{   
    string removeEntry = "foamDictionary ";
    removeEntry += fileToEditPath;
    removeEntry += " -entry \""+entryToEdit+"\"";
    removeEntry += " -remove";
    
    if (!funcDebug)
    {
        removeEntry += " > log.removeEntryFromDict";
    }
    
    Info << "cmd = " << removeEntry << endl;
    systemc(removeEntry, funcDebug, test);

    if (!funcDebug)
    {
        string cleanLog = "rm -rf log.removeEntryFromDict";
        Info << "cmd = " << cleanLog << endl;
        systemc(cleanLog, funcDebug, test);
    }
    
	return;
}


template<class TypeI> 
Foam::word Foam::multiCycleEngineTimeEvo::typeToWord
( 
    const TypeI& elem
)
{
    word elemWord = Foam::name(elem);
    
    return elemWord;
}


template<class TypeI> 
Foam::word Foam::multiCycleEngineTimeEvo::typeListToWord
( 
    const List<TypeI>& elem
)
{
    word elemListWord = "( ";
    
    forAll(elem, itemI)
    {
        elemListWord += typeToWord(elem[itemI]);
        elemListWord += " ";
    }
    
    elemListWord += ")";
    
    return elemListWord;
}



Foam::label Foam::multiCycleEngineTimeEvo::inTimeListCheck
(
    const scalarList& timeList, 
    scalar& timeVal, 
    word timeListName,
    word additionalOutputInfo,
    bool onlyWarning
)
{
    bool foundTime = false;
    label timeValLabel = -1;
    
    scalar tol = 0.001;
    
    forAll(timeList, timeI)
    {
        if
        (
            timeVal < (timeList[timeI]+tol)
            &&
            timeVal > (timeList[timeI]-tol)
        )
        {
            timeVal = timeList[timeI];
            foundTime = true;
            timeValLabel = timeI;
            break;
        } 
    }
    
    if(!foundTime)
    {
        if(onlyWarning)
        {
            Info << tab << "WARNING! Time = " << timeVal << " [CAD] not found in '" << timeListName << "' list!" << nl
                 << tab << tab << additionalOutputInfo << nl
                 << tab << tab << "Available times are: " << timeList  << endl;
        }
        else
        {
            FatalErrorIn
                (
                    "multiCycleEngineTimeEvo.C"
                )   << tab << tab << "Time = " << timeVal << " [CAD] not found in '" << timeListName << "' list!" << nl
                    << tab << tab << additionalOutputInfo << nl
                    << tab << tab << "Available times are: " << timeList
                    << abort(FatalError);
        }
    }
    
    return timeValLabel;
}


Foam::label Foam::multiCycleEngineTimeEvo::inTimeListCheck
(
    const scalarList& timeList,
    const wordList& prefixList,
    scalar& timeVal,
    const word& prefix,
    word timeListName,
    word additionalOutputInfo,
    bool onlyWarning
)
{
    bool foundTime = false;
    label timeValLabel = -1;
    
    scalar tol = 0.001;
    
    DynamicList<scalar> timesForPrefix(0);
    
    forAll(timeList, timeI)
    {
        word prefixI = prefixList[timeI];
        
        if(prefix == prefixI)
        {
            timesForPrefix.append(timeList[timeI]);
            
            if
            (
                timeVal < (timeList[timeI]+tol)
                &&
                timeVal > (timeList[timeI]-tol)
            )
            {
                timeVal = timeList[timeI];
                foundTime = true;
                timeValLabel = timeI;
                break;
            }
        }
    }
    
    if(!foundTime)
    {
        if(onlyWarning)
        {
            Info << nl << tab << "WARNING! Time = " << timeVal << " [CAD] related to prefix '" << prefix << "' not found in '" << timeListName << "' list!" << nl
                 << tab << tab << additionalOutputInfo << nl << endl;
            //Info << tab << tab << "Available times for prefix are: " << timesForPrefix  << endl;
        }
        else
        {
            FatalErrorIn
                (
                    "multiCycleEngineTimeEvo.C"
                )   << tab << tab << "Time = " << timeVal << " [CAD] related to prefix '" << prefix << "' not found in '" << timeListName << "' list!" << nl
                    << tab << tab << additionalOutputInfo << nl
                    << tab << tab << "Available times for prefix are: " << timesForPrefix
                    << abort(FatalError);
        }
    }
    
    return timeValLabel;
}


bool Foam::multiCycleEngineTimeEvo::startsWithPrefix
(
    const string& fileName, 
    const string& prefix
)
{   
    bool fileStartsWithPrefix = false;
    
    std::string stringToCheck = fileName;
    std::string stringPrefix = prefix;
    
    if (stringToCheck.substr(0, stringPrefix.length()) == stringPrefix) 
    {
        fileStartsWithPrefix = true;
    }
    
    return fileStartsWithPrefix;
}


Foam::label Foam::multiCycleEngineTimeEvo::inWordListCheck
(
    const wordList& wordList, 
    const word& userWord, 
    word wordListName,
    word additionalOutputInfo,
    bool onlyWarning
)
{
    bool foundWord = false;
    label userWordLabel = -1;
    
    forAll(wordList, wordI)
    {
        if(userWord == wordList[wordI])
        {
            foundWord = true;
            userWordLabel = wordI;
            break;
        } 
    }
    
    if(!foundWord)
    {
        if(onlyWarning)
        {
            Info << tab << "WARNING! Word = '" << userWord << "' not found in '" << wordListName << "' list!" << nl
                 << tab << tab << additionalOutputInfo << endl;
            //Info << tab << tab << "Available words are: " << wordList  << endl;
        }
        else
        {
            FatalErrorIn
                (
                    "multiCycleEngineTimeEvo.C"
                )   << tab << tab << "Word = '" << userWord << "' not found in '" << wordListName << "' list!" << nl
                    << tab << tab << additionalOutputInfo << nl
                    << tab << tab << "Available words are: " << wordList
                    << abort(FatalError);
        }
    }
    
    return userWordLabel;
}


// ************************************************************************* //
