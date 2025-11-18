    Switch moveMesh(engineSetup.lookup("moveMesh"));
    Switch copyMesh(engineSetup.lookup("copyMesh"));

    if(copyMesh && moveMesh)
    {
        FatalError << "both copyMesh and moveMesh options are switched on.\n"
        << "Set only moveMesh to on if the generated mesh has to be moved to " << IVC << "\n"
        << "Set only copyMesh to on if the mesh at " << IVC << " is already available\n"
        << endl;
    }

    dictionary meshMotionDict(engineSetup.subDict("meshMotion"));

    word meshMotionUtility("moveEngineTopoMesh");

    if(meshMotionDict.found("meshMotionUtility"))
    {
        meshMotionUtility = word(meshMotionDict.lookup("meshMotionUtility"));
    }

    Switch moveMeshInParallel(meshMotionDict.lookupOrDefault("moveMeshInParallel", false));

    label nCores(readLabel(meshMotionDict.lookup("nCores")));

    //- New implementation GG - Handle nCoresForMoveMeshInParallel
    // This is the number of cores used to move the mesh in parallel
    label nCoresForMoveMeshInParallel = nCores;

    if(meshMotionDict.found("nCoresForMoveMeshInParallel"))
    {
        nCoresForMoveMeshInParallel = readLabel(meshMotionDict.lookup("nCoresForMoveMeshInParallel"));
    }

    if(meshMotionDict.found("decomposeCylinderMeshAtIVC"))
    {
        decomposeCylinderMeshAtIVC = Switch(meshMotionDict.lookup("decomposeCylinderMeshAtIVC"));
    }

    ///   

    Switch parallelRun(meshMotionDict.lookupOrDefault("parallelRun", true));

    if(moveMesh)
    {
        Info << "removing mesh-motion directory " << "meshMotionFor" + caseName << endl;

        if(removeCases)
        {
            string removeMeshMotionCase = "rm -rf meshMotionFor" + caseName;
            label iRun1 = runCommand(removeMeshMotionCase, test);
        }

        word engineTopoChangerMesh(meshMotionDict.lookup("engineTopoChangerMesh"));

        Info << "engineTopoChangerMesh is: " << engineTopoChangerMesh << endl;

        const fileName caseNamePath = caseName;

        Time caseRunTime
        (
            Time::controlDictName,
            args.path(),
            caseNamePath
        );

        IOdictionary engineGeometry
        (
            IOobject
            (
                "engineGeometry",
                caseRunTime.constant(),
                caseRunTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );

        if(engineTopoChangerMesh == "pistonLayer")
        {

            scalar deformAngle(readScalar(meshMotionDict.lookup("deformAngle")));

            {
                engineGeometry.remove("deformAngle");
                engineGeometry.add("deformAngle", deformAngle);
            }


            dictionary pistonLayerSubDict(engineGeometry.subDict("piston"));

            scalar minLayerThickness(readScalar(meshMotionDict.lookup("minLayerThickness")));

            {
                engineGeometry.subDict("piston").remove("minLayer");
                engineGeometry.subDict("piston").add("minLayer", minLayerThickness);
                //engineGeometry.add("minLayer", minLayerThickness);
            }

            scalar maxLayerThickness(readScalar(meshMotionDict.lookup("maxLayerThickness")));

            {
                engineGeometry.subDict("piston").remove("maxLayer");
                engineGeometry.subDict("piston").add("maxLayer", maxLayerThickness);
            }

        }

        //- New implementation GG - Handle pistonLayerVariableThickness
        if(engineTopoChangerMesh == "pistonLayerVariableThickness")
        {
            Info << "engineTopoChangerMesh: pistonLayerVariableThickness" << endl;

            {
                engineGeometry.remove("engineTopoChangerMesh");
                engineGeometry.add("engineTopoChangerMesh", "pistonLayerVariableThickness");
            }

            scalar deformAngle(readScalar(meshMotionDict.lookup("deformAngle")));

            {
                engineGeometry.remove("deformAngle");
                engineGeometry.add("deformAngle", deformAngle);
            }


            dictionary pistonLayerSubDict(engineGeometry.subDict("piston"));

            scalar minLayerThickness(readScalar(meshMotionDict.lookup("minLayerThickness")));

            {
                engineGeometry.subDict("piston").remove("minLayer");
                engineGeometry.subDict("piston").add("minLayer", minLayerThickness);
                //engineGeometry.add("minLayer", minLayerThickness);
            }

            scalar maxLayerThickness(readScalar(meshMotionDict.lookup("maxLayerThickness")));

            {
                engineGeometry.subDict("piston").remove("maxLayer");
                engineGeometry.subDict("piston").add("maxLayer", maxLayerThickness);
            }

            scalar addDeltaValue(readScalar(meshMotionDict.lookup("addDelta")));

            {
                engineGeometry.remove("addDelta");
                engineGeometry.add("addDelta", addDeltaValue);
            }

        }
        ///

        Switch checkMeshDuringMotion(meshMotionDict.lookup("checkMeshDuringMeshMotion"));

        engineGeometry.remove("checkMesh");
        engineGeometry.add("checkMesh", checkMeshDuringMotion);

        engineGeometry.regIOobject::write();


        Switch sectorMesh(meshMotionDict.lookup("sectorMesh"));
        Switch oneTangentialCell(meshMotionDict.lookup("oneTangentialCell"));
        scalar distanceTol(readScalar(meshMotionDict.lookup("distanceTol")));

        if(nCores > 1)
        {

            IOdictionary decomposeParDict
            (
                IOobject
                (
                    "decomposeParDict",
                    caseRunTime.system(),
                    caseRunTime,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE,
                    false
                )
            );

            decomposeParDict.remove("numberOfSubdomains");
            decomposeParDict.add("numberOfSubdomains", nCoresForMoveMeshInParallel);

            if(sectorMesh && !oneTangentialCell)
            {
                decomposeParDict.subDict("cylinderZones").remove("remainderCells");
                decomposeParDict.subDict("cylinderZones").add("remainderCells", nCoresForMoveMeshInParallel-1);
            }
            else
            {
                decomposeParDict.subDict("cylinderZones").remove("remainderCells");
                decomposeParDict.subDict("cylinderZones").add("remainderCells", nCoresForMoveMeshInParallel);
            }

            decomposeParDict.remove("distanceTol");
            decomposeParDict.add("distanceTol", distanceTol);

            word methodOfDivision(meshMotionDict.lookupOrDefault<word>("methodOfDivision", "concentric"));

            if(methodOfDivision == "rays")
            {

                decomposeParDict.remove("methodOfDivision");
                decomposeParDict.add("methodOfDivision",methodOfDivision);

                dictionary rayDivisionSubDict(meshMotionDict.subDict("rayDivision"));

                scalar r0(readScalar(rayDivisionSubDict.lookup("r0")));

                decomposeParDict.subDict("rayDivision").remove("r0");
                decomposeParDict.subDict("rayDivision").add("r0", r0);

                vector meshAxis(0, 0, 0);

                if(rayDivisionSubDict.found("meshAxis"))
                {
                    meshAxis = rayDivisionSubDict.lookup("meshAxis");

                    decomposeParDict.subDict("rayDivision").remove("meshAxis");
                    decomposeParDict.subDict("rayDivision").add("meshAxis", meshAxis);

                }

                wordList portsZones(0);
                if(rayDivisionSubDict.found("portsZones"))
                {
                    portsZones = wordList(rayDivisionSubDict.lookup("portsZones"));
                    decomposeParDict.subDict("rayDivision").remove("portsZones");
                    decomposeParDict.subDict("rayDivision").add("portsZones", portsZones);
                }

                decomposeParDict.subDict("rayDivision").remove("portsZones");
                decomposeParDict.subDict("rayDivision").add("portsZones", portsZones);

                if(portsZones.size() > 2)
                {
                    FatalErrorIn(args.executable()) << "A maximum number of two zones has to be specified" << abort(FatalError);
                }

                bool portsInMesh = false;
                label nCoresInPortsZones = 0;
                if(portsZones.size() > 0)
                {
                    nCoresInPortsZones = readLabel(rayDivisionSubDict.lookup("nCoresInPortsZones"));
                    portsInMesh = true;
                }

                if(portsInMesh)
                {

                    label remainderCores = nCoresInPortsZones;
                    label exhaustCores = nCoresInPortsZones/2;
                    label intakeCores = nCoresInPortsZones - exhaustCores;

                    forAll(portsZones, pzi)
                    {

                        label curCores = exhaustCores;

                        if(pzi == 1)
                        {
                            curCores = intakeCores;
                        }


                        dictionary portsDict(rayDivisionSubDict.subDict(portsZones[pzi]+"Coeffs"));


                        label nx = readLabel(portsDict.lookup("nx"));
                        label ny = readLabel(portsDict.lookup("ny"));
                        label nz = readLabel(portsDict.lookup("nz"));

                        decomposeParDict.subDict("rayDivision").subDict(portsZones[pzi]+"Coeffs").remove("nx");
                        decomposeParDict.subDict("rayDivision").subDict(portsZones[pzi]+"Coeffs").remove("ny");
                        decomposeParDict.subDict("rayDivision").subDict(portsZones[pzi]+"Coeffs").remove("nz");

                        decomposeParDict.subDict("rayDivision").subDict(portsZones[pzi]+"Coeffs").add("nx", nx);
                        decomposeParDict.subDict("rayDivision").subDict(portsZones[pzi]+"Coeffs").add("ny", ny);
                        decomposeParDict.subDict("rayDivision").subDict(portsZones[pzi]+"Coeffs").add("nz", nz);

                        if(nx*ny*nz != curCores)
                        {
                            Info << "The decomposition assigned for zone " << portsZones[pzi]
                                << " is " << nx*ny*nz
                                << " does not match the number of available cores for it: " << curCores << abort(FatalError);
                        }

                    }

                }

            }

            decomposeParDict.regIOobject::write();
        }


        Info << "Creating mesh motion case for " << caseName << endl;

        if(dirExist("meshMotionFor"+caseName))
        {
            FatalError << "Mesh motion directory already exists, remove it and rerun the setEngineCase utility" << abort(FatalError) << endl;
        }

        word meshMotionCase = "meshMotionFor"+caseName;
        string createCaseDir = "cp -r " + caseName + " " + meshMotionCase;
        label iRun0 = runCommand(createCaseDir, test);

        scalar startTDC(readScalar(meshMotionDict.lookup("startTDC")));

        scalar thetaAtMinDisplacement = 0;

        if(pinLength > 0)
        {
            // correct TDC with crank angle of minimum volume

            scalar dThetaMin = 1e-3;
            label nSteps = scalar(360)/dThetaMin;

            scalar minDisplacement = GREAT;

            for(label kk = 0; kk < nSteps; kk++)
            {

                scalar curAngle = -180 + scalar(kk) * dThetaMin;

                scalar pistonPos = pistonPosition(curAngle, stroke, conRodLength, pinLength);

                if(pistonPos < minDisplacement)
                {
                    minDisplacement = pistonPos;
                    thetaAtMinDisplacement = curAngle;
                }
            }

            Info << "Pin Offset is " << pinLength << " m, estimated angle of minimum volume is " << thetaAtMinDisplacement << " ATDC" << endl;
            
            Info << "correcting startTDC value to " << thetaAtMinDisplacement << endl;
            
            scalar thetaDec = static_cast<float>(static_cast<int>(thetaAtMinDisplacement * 10.)) / 10.;

            startTDC += thetaDec;
            
            
        }

        scalar endMeshMotionTime = startTDC+360;
        endMeshMotionTime = max(endMeshMotionTime, IVC);
        
        if(meshMotionDict.found("endMeshMotionTime"))
        {
            endMeshMotionTime = readScalar(meshMotionDict.lookup("endMeshMotionTime"));        
        }

        if(IVC < startTDC && IVC > endMeshMotionTime)
        {
            FatalError << "specified IVC timing lower than TDC value: " << startTDC
                        << " or higher than the end time for mesh motion: " << endMeshMotionTime << endl;
        }

        scalar nIntervalsForMeshMotion(readScalar(meshMotionDict.lookup("nIntervalsForMeshMotion")));

        scalar writeIntervalForMeshMotion = (IVC - startTDC)/nIntervalsForMeshMotion;
        writeIntervalForMeshMotion = max(writeIntervalForMeshMotion, SMALL);

        scalar deltaThetaForMeshMotion(readScalar(meshMotionDict.lookup("deltaT")));

        fileName meshCasePath(meshMotionDict.lookup("meshCasePath"));


        string copyMeshDir = "cp -r " + meshCasePath + "/constant/polyMesh " + meshMotionCase + "/constant/";
        label iRun1 = runCommand(copyMeshDir, test);


        const fileName meshMotionCaseNamePath = meshMotionCase;

        Time meshMotionCaseRunTime
        (
            Time::controlDictName,
            args.path(),
            meshMotionCaseNamePath
        );

        IOdictionary controlDict
        (
            IOobject
            (
                "controlDict",
                meshMotionCaseRunTime.system(),
                meshMotionCaseRunTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );

        controlDict.remove("multipleTimeSteps");
        controlDict.remove("startTimes");
        controlDict.remove("timeSteps");
        controlDict.remove("writeIntervals");
        controlDict.remove("writeInterval");
        controlDict.remove("startTime");
        controlDict.remove("endTime");

        controlDict.add("writeInterval", writeIntervalForMeshMotion);
        controlDict.add("startTime", startTDC);
        controlDict.add("endTime", endMeshMotionTime);
        controlDict.add("deltaT", deltaThetaForMeshMotion);

        controlDict.remove("writeFormat");
        controlDict.add("writeFormat", "binary");

        controlDict.regIOobject::write();

        //if(parallelRun)
        if(nCores > 1)
        {
            string decomposeCylinderMeshCmd = "decomposeCylinderMesh -case " + meshMotionCase + " > " + meshMotionCase+".decomposeCylinderMesh.log";
            logFileNames.append(meshMotionCase+".decomposeCylinderMesh.log");

            label iRun2 = runCommand(decomposeCylinderMeshCmd, test);
            
            
            string createStartTimeDirectoryCmd = "mkdir " + meshMotionCase + "/" + Foam::name(startTDC);
            
            label iRun20 = runCommand(createStartTimeDirectoryCmd, test);
            
            
            string moveProcessorIndexingCmd = "mv " + meshMotionCase + "/constant/processorIndexing " + meshMotionCase + "/" + Foam::name(startTDC);
            
            label iRun21 = runCommand(moveProcessorIndexingCmd, test);
        }

        string removeModifiers = "rm " + meshMotionCase + "/constant/polyMesh/meshModifiers";
        label iRun3 = runCommand(removeModifiers, test, false);

        Info << "Checking the mesh" << endl;
        string checkMeshCmd = "checkMesh -case " + meshMotionCase + " -constant > " + meshMotionCase + ".check.log";
        logFileNames.append(meshMotionCase + ".check.log");

        label iRun4 = runCommand(checkMeshCmd, test);

        Info << "Moving the mesh from " << startTDC << " to " << endMeshMotionTime << endl;

        if(!moveMeshInParallel)
        {
            string moveEngineTopoMeshCmd =
                                            meshMotionUtility +
                                            " -case " + meshMotionCase +
                                            " -startTime " + Foam::name(startTDC) +
                                            " -endTime " + Foam::name(endMeshMotionTime) +
                                            " -deltaTheta " + Foam::name(deltaThetaForMeshMotion) +
                                            " > " + meshMotionCase + ".move.log";

            logFileNames.append(meshMotionCase + ".move.log");

            label iRun5 = runCommand(moveEngineTopoMeshCmd, test);
        }
        else
        {

            string decomposeParMeshMotionCmd = "decomposePar -case " + meshMotionCase + " > " + meshMotionCase + ".decomposeForMove.log";

            logFileNames.append(meshMotionCase + ".decomposeForMove.log");

            label iRun50 = runCommand(decomposeParMeshMotionCmd, test);

            string moveEngineTopoMeshCmd =  "mpirun -np " + Foam::name(nCoresForMoveMeshInParallel) + " " +
                                            meshMotionUtility +
                                            " -parallel -case " + meshMotionCase +
                                            " -startTime " + Foam::name(startTDC) +
                                            " -endTime " + Foam::name(endMeshMotionTime) +
                                            " -deltaTheta " + Foam::name(deltaThetaForMeshMotion) +
                                            " > " + meshMotionCase + ".move.log";

            logFileNames.append(meshMotionCase + ".move.log");

            label iRun5 = runCommand(moveEngineTopoMeshCmd, test);
        
// CHANGED <======================================================================================================================================
            string reconstructParMeshMotionCmd = "reconstructParMesh -case " + meshMotionCase + " -time " + Foam::name(IVC);
            if (meshMotionDict.found("mergeTol"))
            {
                const scalar mergeTol(readScalar(meshMotionDict.lookup("mergeTol")));
                Info << "mergeTol: " << Foam::name(mergeTol) << endl; 
                reconstructParMeshMotionCmd += (" -mergeTol " + Foam::name(mergeTol));
            }
            reconstructParMeshMotionCmd += " > " + meshMotionCase + ".reconstructParMeshForMove.log";
// CHANGED <======================================================================================================================================

            logFileNames.append(meshMotionCase + ".reconstructParMeshForMove.log");

            label iRun51 = runCommand(reconstructParMeshMotionCmd, test);

            string reconstructParMotionCmd = "reconstructPar -case " + meshMotionCase
                                                    + " -time " + Foam::name(IVC)
                                                    +  " > " + meshMotionCase + ".reconstructForMove.log";

            logFileNames.append(meshMotionCase + ".reconstructParForMove.log");

            label iRun52 = runCommand(reconstructParMotionCmd, test);

            string decomposeCylinderMeshAfterCmd = "decomposeCylinderMesh -case " + meshMotionCase
                                                    + " -time " + Foam::name(IVC) + " -getEngineCylinderDecomposition "
                                                    +  " > " + meshMotionCase + ".decomposeCylinderMeshAfterMove.log";

            logFileNames.append(meshMotionCase + ".decomposeCylinderMeshAfterMove.log");

            label iRun53 = runCommand(decomposeCylinderMeshAfterCmd, test);

            //- New Implementattion GG - Handle decomposeParDict for moveMeshInParallel
            if(nCores != nCoresForMoveMeshInParallel)
            {
                IOdictionary decomposeParDict
                (
                    IOobject
                    (
                        "decomposeParDict",
                        caseRunTime.system(),
                        caseRunTime,
                        IOobject::MUST_READ,
                        IOobject::NO_WRITE,
                        false
                    )
                );

                decomposeParDict.remove("numberOfSubdomains");
                decomposeParDict.add("numberOfSubdomains", nCores);

                if(sectorMesh && !oneTangentialCell)
                {
                    decomposeParDict.subDict("cylinderZones").remove("remainderCells");
                    decomposeParDict.subDict("cylinderZones").add("remainderCells", nCores-1);
                }
                else
                {
                    decomposeParDict.subDict("cylinderZones").remove("remainderCells");
                    decomposeParDict.subDict("cylinderZones").add("remainderCells", nCores);
                }

                decomposeParDict.add("correctLayeringFaces","on");

                decomposeParDict.regIOobject::write();
                decomposeCylinderMeshAtIVC = true; 
            }
            ///

        }

        fileName fileTemplatePath(createCaseDict.lookup("templateCasePath"));

        Info << "Mesh successfully moved, copying directory IVC from " << fileTemplatePath << " to case " << caseName << endl;

        string copyIVCDir = "cp -r " + fileTemplatePath + "/IVC " + caseName + "/" + Foam::name(IVC);
        label iRun6 = runCommand(copyIVCDir, test);


        Info << "Mesh successfully moved, copying polyMesh directory from  " << meshMotionCase << " to case " << caseName << endl;

        string copyIVCMeshDir = "cp -r " + meshMotionCase + "/" + Foam::name(IVC) + "/polyMesh " + caseName + "/" + Foam::name(IVC);
        label iRun7 = runCommand(copyIVCMeshDir, test);

        if(engineTopoChangerMesh=="simplePiston" || engineTopoChangerMesh=="simpleSplitCycle" || engineTopoChangerMesh=="simpleExpanderSplitCycle")
        {
            string copyPolyMeshOwner = "cp -r " + meshMotionCase + "/constant/polyMesh/owner " + caseName + "/" + Foam::name(IVC) + "/polyMesh/";
            label iRun61 = runCommand(copyPolyMeshOwner, test);

            string copyPolyMeshNeighbour = "cp -r " + meshMotionCase + "/constant/polyMesh/neighbour " + caseName + "/" + Foam::name(IVC) + "/polyMesh/";
            label iRun62 = runCommand(copyPolyMeshNeighbour, test);

            string copyPolyMeshBoundary = "cp -r " + meshMotionCase + "/constant/polyMesh/boundary " + caseName + "/" + Foam::name(IVC) + "/polyMesh/";
            label iRun63 = runCommand(copyPolyMeshBoundary, test);

            string copyPolyMeshFaces = "cp -r " + meshMotionCase + "/constant/polyMesh/faces " + caseName + "/" + Foam::name(IVC) + "/polyMesh/";
            label iRun64 = runCommand(copyPolyMeshFaces, test);

            string faceZonesPath = meshMotionCase + "/constant/polyMesh/faceZones";


            Info << "faceZonesPath = " << faceZonesPath << endl;

            if(fileExist(faceZonesPath))
            {
                string copyPolyMeshFaceZones = "cp -r " + meshMotionCase + "/constant/polyMesh/faceZones " + caseName + "/" + Foam::name(IVC) + "/polyMesh/";
                label iRun65 = runCommand(copyPolyMeshFaceZones, test, false);
            }

            if(fileExist(meshMotionCase + "/constant/polyMesh/cellZones"))
            {
                string copyPolyMeshCellZones = "cp -r " + meshMotionCase + "/constant/polyMesh/cellZones " + caseName + "/" + Foam::name(IVC) + "/polyMesh/";
                label iRun66 = runCommand(copyPolyMeshCellZones, test, false);
            }

            if(fileExist(meshMotionCase + "/constant/polyMesh/pointZones"))
            {
                string copyPolyMeshPointZones = "cp -r " + meshMotionCase + "/constant/polyMesh/pointZones " + caseName + "/" + Foam::name(IVC) + "/polyMesh/";
                label iRun67 = runCommand(copyPolyMeshPointZones, test, false);
            }
        }

        if(nCores > 1)
        {
            string copyEngineCylinderDecomposition =
                        "cp  " + meshMotionCase + "/" + Foam::name(IVC) + "/engineCylinderDecomposition " + caseName + "/" + Foam::name(IVC);
            label iRun8 = runCommand(copyEngineCylinderDecomposition, test);
        }

        Info << "Checking IVC mesh" << endl;

        string checkMeshIVCCmd = "checkMesh -case " + caseName + " -time " + Foam::name(IVC) + " > " + caseName + ".IVC.check.log";
        logFileNames.append(caseName + ".IVC.check.log");

        label iRun9 = runCommand(checkMeshIVCCmd, test);

        Switch checkParallelMeshMotion(false);

        if(meshMotionDict.found("checkParallelMeshMotion"))
        {
            checkParallelMeshMotion = Switch(meshMotionDict.lookup("checkParallelMeshMotion"));
        }

        if(checkParallelMeshMotion)
        {

            scalar endTimeForParallelMeshMotion = readScalar(meshMotionDict.lookup("endTimeForParallelMeshMotion"));

            string decomposeMeshInParallel = "decomposePar -case " + meshMotionCase;

            label iRun9 = runCommand(decomposeMeshInParallel, test);

            string moveEngineTopoMeshParCmd =  "mpirun -np " + Foam::name(nCoresForMoveMeshInParallel) +
                                            " " + meshMotionUtility + " -case " + meshMotionCase +
                                            " -startTime " + Foam::name(startTDC) +
                                            " -endTime " + Foam::name(endTimeForParallelMeshMotion) +
                                            " -deltaTheta " + Foam::name(deltaThetaForMeshMotion) +
                                            " -parallel" +
                                            " > " + meshMotionCase + ".move.log";

            logFileNames.append(meshMotionCase + ".move.log");

            label iRun10 = runCommand(moveEngineTopoMeshParCmd, test);

        }



    }
    else if(copyMesh)
    {

        fileName meshMotionCasePath(meshMotionDict.lookup("meshToCopy"));

        Info << "Mesh at " << IVC << " available here: " << meshMotionCasePath << endl;

        fileName fileTemplatePath(createCaseDict.lookup("templateCasePath"));

        Info << "Copying directory IVC from " << fileTemplatePath << " to case " << caseName << endl;

        string copyIVCDir = "cp -r " + fileTemplatePath + "/IVC " + caseName + "/" + Foam::name(IVC);
        label iRun6 = runCommand(copyIVCDir, test);

        Info << "Mesh successfully moved, copying polyMesh directory from  " << meshMotionCasePath << " to case " << caseName << endl;

        string copyIVCMeshDir = "cp -r " + meshMotionCasePath + "/" + Foam::name(IVC) + "/polyMesh " + caseName + "/" + Foam::name(IVC);
        label iRun7 = runCommand(copyIVCMeshDir, test);

        if(nCores > 1 && !decomposeCylinderMeshAtIVC)
        {
            string copyEngineCylinderDecomposition = "cp  " + meshMotionCasePath + "/" + Foam::name(IVC) + "/engineCylinderDecomposition " + caseName + "/" + Foam::name(IVC);
            string copyDecomposeParDict = "cp  " + meshMotionCasePath + "/system/decomposeParDict " + caseName + "/system";
            label iRun8 = runCommand(copyEngineCylinderDecomposition, test);
            label iRun81 = runCommand(copyDecomposeParDict, test);
        }

        Info << "Checking IVC mesh" << endl;

        string checkMeshIVCCmd = "checkMesh -case " + caseName + " -time " + Foam::name(IVC) + " > " + caseName + ".IVC.check.log";
        logFileNames.append(caseName + ".IVC.check.log");

        label iRun9 = runCommand(checkMeshIVCCmd, test);

        Info << "Copying the engineGeometryFile from " << meshMotionCasePath << " to " << caseName << endl;

        string copyEngineGeometryFile = "cp " + meshMotionCasePath + "/constant/engineGeometry " + caseName+ "/constant";
        label iRun10 = runCommand(copyEngineGeometryFile, test);

        Info << "Checking engine geometry parameters after copying the mesh" << endl;

        const fileName caseNamePath = caseName;

        Time caseRunTime
        (
            Time::controlDictName,
            args.path(),
            caseNamePath
        );

        IOdictionary engineGeometry
        (
            IOobject
            (
                "engineGeometry",
                caseRunTime.constant(),
                caseRunTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );

        dimensionedScalar boreMeshMotion(engineGeometry.lookup("bore"));

        Info << "bore = " << bore << ", boreMeshMotion = " << boreMeshMotion.value() << endl;

        if(meshMotionDict.lookupOrDefault("noGeometryCheck", false))
        {

            if(bore != boreMeshMotion.value())
            {
                FatalError << "Bore from mesh motion case is " << boreMeshMotion.value() << ", user specified a value equal to " << bore
                            << "\nCheck mesh motion case or geometry definition in controlFileName" << abort(FatalError) <<  endl;
            }

            dimensionedScalar strokeMeshMotion(engineGeometry.lookup("stroke"));

            if(stroke != strokeMeshMotion.value())
            {
                FatalError << "Stroke from mesh motion case is " << strokeMeshMotion.value() << ", user specified a value equal to " << stroke
                            << "\nCheck mesh motion case or geometry definition in controlFileName" << abort(FatalError) << endl;
            }

            dimensionedScalar crlMeshMotion(engineGeometry.lookup("conRodLength"));

            if(conRodLength != crlMeshMotion.value())
            {
                FatalError << "Stroke from connecting rod length case is " << crlMeshMotion.value() << ", user specified a value equal to " << conRodLength
                            << "\nCheck mesh motion case or geometry definition in controlFileName" << abort(FatalError) << endl;
            }

        }

        scalar speed(readScalar(engineGeometryDict.lookup("speedRPM")));

        {
            engineGeometry.remove("rpm");
            engineGeometry.add("rpm", dimensionedScalar("speed", dimless/dimTime, speed));
        }

        scalar swirlRatio(readScalar(engineGeometryDict.lookup("swirlRPMRatio")));

        {
            engineGeometry.remove("swirlRPMRatio");
            engineGeometry.add("swirlRPMRatio", dimensionedScalar("swirlRPMRatio", dimless, swirlRatio));
        }

        scalar swirlProfile(readScalar(engineGeometryDict.lookup("swirlProfile")));

        {
            engineGeometry.remove("swirlProfile");
            engineGeometry.add("swirlProfile", dimensionedScalar("swirlProfile", dimless, swirlProfile));
        }

        vector swirlAxis(engineGeometryDict.lookup("swirlAxis"));

        {
            engineGeometry.remove("swirlAxis");
            engineGeometry.add("swirlAxis", swirlAxis);
        }

        vector swirlCenter(engineGeometryDict.lookup("swirlCenter"));

        {
            engineGeometry.remove("swirlCenter");
            engineGeometry.add("swirlCenter", swirlCenter);
        }

        scalar uprimeUpRatio(readScalar(engineGeometryDict.lookup("uprimeUpRatio")));

        {
            engineGeometry.remove("Cup");
            engineGeometry.add("Cup", uprimeUpRatio);
        }

        scalar lintBoreRatio(readScalar(engineGeometryDict.lookup("lintBoreRatio")));
        {
            engineGeometry.remove("CL");
            engineGeometry.add("CL", lintBoreRatio);
        }

        engineGeometry.regIOobject::write();


    }
    else
    {
        Info << "Mesh is already available in the template case, both moveMesh and copyMesh set to off. Setting speed and turbulence parameters." << endl;

        Info << "Copying IVC directory from the template case" << endl;

        fileName fileTemplatePath(createCaseDict.lookup("templateCasePath"));

        string copyIVC = "cp -r " + fileTemplatePath + "/" + Foam::name(IVC) + " " + caseName;
        label iRun1 = runCommand(copyIVC, test);

        const fileName caseNamePath = caseName;

        Time caseRunTime
        (
            Time::controlDictName,
            args.path(),
            caseNamePath
        );

        IOdictionary engineGeometry
        (
            IOobject
            (
                "engineGeometry",
                caseRunTime.constant(),
                caseRunTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );

        scalar speed(readScalar(engineGeometryDict.lookup("speedRPM")));

        {
            engineGeometry.remove("rpm");
            engineGeometry.add("rpm", dimensionedScalar("speed", dimless/dimTime, speed));
        }

        scalar swirlRatio(readScalar(engineGeometryDict.lookup("swirlRPMRatio")));

        {
            engineGeometry.remove("swirlRPMRatio");
            engineGeometry.add("swirlRPMRatio", dimensionedScalar("swirlRPMRatio", dimless, swirlRatio));
        }

        scalar swirlProfile(readScalar(engineGeometryDict.lookup("swirlProfile")));

        {
            engineGeometry.remove("swirlProfile");
            engineGeometry.add("swirlProfile", dimensionedScalar("swirlProfile", dimless, swirlProfile));
        }

        vector swirlAxis(engineGeometryDict.lookup("swirlAxis"));

        {
            engineGeometry.remove("swirlAxis");
            engineGeometry.add("swirlAxis", swirlAxis);
        }

        vector swirlCenter(engineGeometryDict.lookup("swirlCenter"));

        {
            engineGeometry.remove("swirlCenter");
            engineGeometry.add("swirlCenter", swirlCenter);
        }

        scalar uprimeUpRatio(readScalar(engineGeometryDict.lookup("uprimeUpRatio")));

        {
            engineGeometry.remove("Cup");
            engineGeometry.add("Cup", uprimeUpRatio);
        }

        scalar lintBoreRatio(readScalar(engineGeometryDict.lookup("lintBoreRatio")));
        {
            engineGeometry.remove("CL");
            engineGeometry.add("CL", lintBoreRatio);
        }

        engineGeometry.regIOobject::write();

    }

