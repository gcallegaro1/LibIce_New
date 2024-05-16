if(meshNozzles)
{
    
    const label nPortsPoints = 16;
    
    dictionary portsDict(meshParametersDict.subDict("nozzles"));

    label nIntakePorts(readLabel(portsDict.lookup("nNozzles")));
    scalarField intakePortAngles(portsDict.lookup("portAngles"));
    scalarField intakeSwirlAngles(portsDict.lookup("swirlAngles"));

    scalarField iDiam(portsDict.lookup("Dnozzles"));
    scalarField iLLengths(portsDict.lookup("LNozzles"));
    scalarField nozzleAR(portsDict.lookup("nozzleAR"));
    scalarField iHLengths(portsDict.lookup("HNozzles"));
    
    scalarField zOffset(portsDict.lookup("zOffset"));

    labelList inSide(portsDict.lookup("nSide"));
    labelList inX(portsDict.lookup("nX"));
    labelList inY(portsDict.lookup("nY"));
    labelList inL(portsDict.lookup("nL"));

    wordList portTypes(portsDict.lookup("nozzleTypes"));

    vectorField intakePoints(nPortsPoints*nIntakePorts);

    forAll(intakeSwirlAngles, ia)
    {
        intakeSwirlAngles[ia] = constant::mathematical::pi*intakeSwirlAngles[ia]/180.0;
        Info << "nozzle swirl = " << intakeSwirlAngles[ia] << endl;
    }


    for(label nip = 0; nip < nIntakePorts; nip++)
    {
        
        
        scalar portRadius = iDiam[nip]/2.0;        
                
        Info << "Creating mesh for nozzle " << nip << endl;

        OFstream meshPointsFile(path/"constant"/"portsPoints");
        OFstream arcFile(path/"constant"/"portsArcs");
        OFstream meshBlocksFile(path/"constant"/"portsBlocks");
        OFstream pointsProjectFile(path/"constant"/"pointsProject");
        OFstream facesProjectFile(path/"constant"/"facesProject");

        OFstream inletFacesFile(path/"constant"/"inletFaces");
        OFstream inletWallFacesFile(path/"constant"/"inletWalls");
        OFstream inletPortFacesFile(path/"constant"/"inletPorts");

        OFstream exhaustFacesFile(path/"constant"/"exhaustFaces");
        OFstream exhaustWallFacesFile(path/"constant"/"exhaustWalls");
        OFstream exhaustPortFacesFile(path/"constant"/"exhaustPorts");

        OFstream piston1FacesFile(path/"constant"/"piston1Faces");
        OFstream piston2FacesFile(path/"constant"/"piston2Faces");
        OFstream linerFacesFile(path/"constant"/"linerFaces");

        OFstream injectorInletFacesFile(path/"constant"/"injectorInletFaces");
        OFstream injectorWallFacesFile(path/"constant"/"injectorWallFaces");
        OFstream injectorPortFacesFile(path/"constant"/"injectorPortFaces");

        scalar curLength = iLLengths[nip];

        scalar cos45 = ::sqrt(2.0)/2.0;

        scalar cylRadius = (1.0+boreTol)*bore/2.0;
        
        Info << "cylRadius = " << cylRadius << endl;

        scalar rotAngle = intakePortAngles[nip];
        
        intakePoints[0] = vector(-portRadius*cos45, -cylRadius, -portRadius*cos45);
        intakePoints[1] = vector(portRadius*cos45, -cylRadius, -portRadius*cos45);

        intakePoints[2] = vector(-portRadius*cos45*nozzleAR[nip], -cylRadius, -portRadius*cos45*nozzleAR[nip]);
        intakePoints[3] = vector(portRadius*cos45*nozzleAR[nip], -cylRadius, -portRadius*cos45*nozzleAR[nip]);

        intakePoints[4] = vector(-portRadius*cos45*nozzleAR[nip], -cylRadius, portRadius*cos45*nozzleAR[nip]);
        intakePoints[5] = vector(portRadius*cos45*nozzleAR[nip], -cylRadius, portRadius*cos45*nozzleAR[nip]);

        intakePoints[6] = vector(-portRadius*cos45, -cylRadius, portRadius*cos45);
        intakePoints[7] = vector(portRadius*cos45, -cylRadius, portRadius*cos45);
       
        for(label npi = nPortsPoints/2 ; npi < nPortsPoints; npi++)
        {
            Info << "npi ports = " << npi << endl;
            intakePoints[npi] = intakePoints[npi-nPortsPoints/2] ;
            intakePoints[npi].y() -= iLLengths[nip] ;
        }

        Info << "nozzle 1" << endl;
        
        // translate the intake points by Z
        for(label npi = 0; npi < nPortsPoints; npi++)
        {
            if(zOffset[nip] < 0)
            {
                intakePoints[npi].z() += (-.5*iHLengths[nip]+zOffset[nip]) ;
            }
            else
            {
                intakePoints[npi].z() += (.5*iHLengths[nip]+zOffset[nip]) ;
            }
        }
        
        Info << "nozzle 2" << endl;

        for(label npi = 0 ; npi < nPortsPoints; npi++)
        {
            //Info << "npi = " << npi << ", x = " << intakePoints[npi + nPortsPoints*nip].x() << ", y = " << intakePoints[npi + nPortsPoints*nip].y() << ", z = " << intakePoints[npi + nPortsPoints*nip].z() << endl;
            //Info << intakePoints[npi].x() << "\t" << intakePoints[npi].y() << "\t" << intakePoints[npi].z() << endl;
        }

        // adapt front surface to the cylinder bore
        vector ip0 = intakePoints[0];

        for(label npi = 0 ; npi < nPortsPoints/2; npi++)
        {
            Info << "corrFactor = " << -::sqrt(sqr(cylRadius) - sqr(intakePoints[npi].x())) << endl;
            intakePoints[npi].y() = -::sqrt(sqr(cylRadius) - sqr(intakePoints[npi].x())) ;
        }

        Info << "nozzle 3" << endl;
        
        Info << "nozzle  adaptation to cylinder" << endl;
        /*
        for(label npi = 0 ; npi < nPortsPoints; npi++)
        {
            //Info << "npi = " << npi << ", x = " << intakePoints[npi + nPortsPoints*nip].x() << ", y = " << intakePoints[npi + nPortsPoints*nip].y() << ", z = " << intakePoints[npi + nPortsPoints*nip].z() << endl;
            Info << intakePoints[npi + nPortsPoints*nip].x() << "\t" << intakePoints[npi + nPortsPoints*nip].y() << "\t" << intakePoints[npi + nPortsPoints*nip].z() << endl;
        }
        */

        Info << "nozzle  swirl " << endl;

        Info << "nozzle  rotation" << endl;

        Info << "nozzle  translation" << endl;
        for(label npi = nPortsPoints/2 ; npi < nPortsPoints; npi++)
        {
            scalar deltaX = curLength  * ::tan(intakeSwirlAngles[nip]);
            intakePoints[npi].x() +=  deltaX;
        }


        for(label npi = 0 ; npi < nPortsPoints; npi++)
        {
            Info << intakePoints[npi].x() << "\t" << intakePoints[npi].y() << "\t" << intakePoints[npi].z() << endl;
        }

        // project points on to the cylinder
        
        /*
        forAll(pointsToProject, pointi)
        {
            pointsProjectFile   <<   "project" << token::SPACE
                            <<  pointsToProject[pointi][0] << token::SPACE
                            <<  pointsToProject[pointi][1] << token::SPACE
                            << "(cylLiner)" << endl;
        }
        */

        // arcs

        labelList arc0(4*2);
        labelList arc1(4*2);

        arc0[0] = (0);
        arc0[1] = (1);
        arc0[2] = (7);
        arc0[3] = (6);
        arc0[4] = (8);
        arc0[5] = (9);
        arc0[6] = (15);
        arc0[7] = (14);

        arc1[0] = (1);
        arc1[1] = (7);
        arc1[2] = (6);
        arc1[3] = (0);
        arc1[4] = (9);
        arc1[5] = (15);
        arc1[6] = (14);
        arc1[7] = (8);

        vectorField arcRadii(arc0.size(), vector::zero);
        label nArcs = arcRadii.size();

        //forAll(arcRadii, ri)
        {

            arcRadii[0].x() = 0;
            arcRadii[0].z() = -portRadius;
            arcRadii[0].y() = intakePoints[0].y();

            arcRadii[1].x() = portRadius;
            arcRadii[1].z() = 0;
            arcRadii[1].y() = intakePoints[0].y();

            arcRadii[2].x() = 0;
            arcRadii[2].z() = portRadius;
            arcRadii[2].y() = intakePoints[0].y();

            arcRadii[3].x() = -portRadius;
            arcRadii[3].z() = 0;
            arcRadii[3].y() = intakePoints[0].y();

            arcRadii[0+nArcs/2].x() = 0;
            arcRadii[0+nArcs/2].z() = -portRadius;
            arcRadii[0+nArcs/2].y() = ip0.y() - iLLengths[nip];


            arcRadii[1+nArcs/2].x() = portRadius;
            arcRadii[1+nArcs/2].z() = 0;
            arcRadii[1+nArcs/2].y() = ip0.y() - iLLengths[nip];


            arcRadii[2+nArcs/2].x() = 0;
            arcRadii[2+nArcs/2].z() = portRadius;
            arcRadii[2+nArcs/2].y() = ip0.y() - iLLengths[nip];


            arcRadii[3+nArcs/2].x() = -portRadius;
            arcRadii[3+nArcs/2].z() = 0;
            arcRadii[3+nArcs/2].y() = ip0.y() - iLLengths[nip];
                       
            // new points

            scalar deltaX = curLength  * ::tan(intakeSwirlAngles[nip]);

            arcRadii[0+nArcs/2].x() += deltaX;
            arcRadii[1+nArcs/2].x() += deltaX;
            arcRadii[2+nArcs/2].x() += deltaX;
            arcRadii[3+nArcs/2].x() += deltaX;

        }

        for(label narc = 0 ; narc < nArcs/2; narc++)
        {
            arcRadii[narc].y() = -::sqrt(sqr(cylRadius) - sqr(arcRadii[narc].x())) ;
        }


        forAll(arcRadii, ri)
        {
            Info << arcRadii[ri].x() << "\t" << arcRadii[ri].y() << "\t" << arcRadii[ri].z() << endl;
        }


        forAll(intakePoints, pointi)
        {

            meshPointsFile << "(" << token::SPACE
                << intakePoints[pointi].x() << token::SPACE
                << intakePoints[pointi].y() << token::SPACE
                << intakePoints[pointi].z() << token::SPACE
                << ")" << endl;

        }


        for(label ai = 0; ai < arc0.size(); ai++)
        {
            arcFile << "arc "
                    << arc0[ai] << token::SPACE
                    << arc1[ai] << token::SPACE
                    << "(" << token::SPACE
                    << arcRadii[ai].x() << token::SPACE
                    << arcRadii[ai].y() << token::SPACE
                    << arcRadii[ai].z() << token::SPACE
                    << ")" << endl;

        }

        // port arcs

        labelList portArc0(2);
        labelList portArc1(2);

        portArc0[0] = (2);
        portArc0[1] = (4);

        portArc1[0] = (3);
        portArc1[1] = (5);

        vectorField portArcRadii(portArc0.size(), vector::zero);

        label nPortArcs = portArcRadii.size();

        //forAll(arcRadii, ri)
        {

            portArcRadii[0].x() = 0;
            portArcRadii[0].z() = intakePoints[2].z();
            portArcRadii[0].y() = intakePoints[2].y();

            portArcRadii[1].x() = 0;
            portArcRadii[1].z() = intakePoints[4].z();
            portArcRadii[1].y() = intakePoints[4].y();

        }

        for(label narc = 0 ; narc < nPortArcs; narc++)
        {
            portArcRadii[narc].y() = -::sqrt(sqr(cylRadius) - sqr(portArcRadii[narc].x())) ;
        }
        


        for(label ai = 0; ai < nPortArcs; ai++)
        {
            arcFile << "arc "
                    << portArc0[ai] << token::SPACE
                    << portArc1[ai] << token::SPACE
                    << "(" << token::SPACE
                    << portArcRadii[ai].x() << token::SPACE
                    << portArcRadii[ai].y() << token::SPACE
                    << portArcRadii[ai].z() << token::SPACE
                    << ")" << endl;

        }

        // blocks

        Info << "nozzle block 1" << endl;

        PtrList<labelList> blocks(nNozzBlocks);

        for(label  nb = 0; nb < nNozzBlocks; nb++)
        {
            blocks.set
            (
                nb,
                new labelList(8)
            );
        }
        Info << "nozzle block 2" << endl;

        // block 0

        blocks[0][3] = 0;
        blocks[0][2] = 1;
        blocks[0][0] = blocks[0][3] + nPortsPoints/2;
        blocks[0][1] = blocks[0][2] + nPortsPoints/2;

        blocks[0][7] = 2;
        blocks[0][6] = 3;
        blocks[0][4] = blocks[0][7] + nPortsPoints/2;
        blocks[0][5] = blocks[0][6] + nPortsPoints/2;

        // block 1

        blocks[1][3] = 3;
        blocks[1][2] = 1;
        blocks[1][0] = blocks[1][3] + nPortsPoints/2;
        blocks[1][1] = blocks[1][2] + nPortsPoints/2;

        blocks[1][7] = 5;
        blocks[1][6] = 7;
        blocks[1][4] = blocks[1][7] + nPortsPoints/2;
        blocks[1][5] = blocks[1][6] + nPortsPoints/2;

        // block 2
        blocks[2][3] = 4;
        blocks[2][2] = 5;
        blocks[2][0] = blocks[2][3] + nPortsPoints/2;
        blocks[2][1] = blocks[2][2] + nPortsPoints/2;

        blocks[2][7] = 6;
        blocks[2][6] = 7;
        blocks[2][4] = blocks[2][7] + nPortsPoints/2;
        blocks[2][5] = blocks[2][6] + nPortsPoints/2;

        // block 3

        blocks[3][3] = 0;
        blocks[3][2] = 2;
        blocks[3][0] = blocks[3][3] + nPortsPoints/2;
        blocks[3][1] = blocks[3][2] + nPortsPoints/2;

        blocks[3][7] = 6;
        blocks[3][6] = 4;
        blocks[3][4] = blocks[3][7] + nPortsPoints/2;
        blocks[3][5] = blocks[3][6] + nPortsPoints/2;


        // block 4

        blocks[4][3] = 2;
        blocks[4][2] = 3;
        blocks[4][0] = blocks[4][3] + nPortsPoints/2;
        blocks[4][1] = blocks[4][2] + nPortsPoints/2;

        blocks[4][7] = 4;
        blocks[4][6] = 5;
        blocks[4][4] = blocks[4][7] + nPortsPoints/2;
        blocks[4][5] = blocks[4][6] + nPortsPoints/2;

        Info << "end nozzle blocks" << endl;


        List<labelList> blockRes(nNozzBlocks);

        for(label  nb = 0; nb < nNozzBlocks; nb++)
        {
            Info << "nozzle blockRes append, nb = " << nb << endl;
            blockRes[nb] = ( labelList(3, 0));
        }

        Info << "nozzle blockRes 1" << endl;

        blockRes[0][0] = inX[nip];
        blockRes[0][1] = inL[nip];
        blockRes[0][2] = inSide[nip];

        blockRes[1][0] = inSide[nip];
        blockRes[1][1] = inL[nip];
        blockRes[1][2] = inX[nip];

        blockRes[2][0] = inX[nip];
        blockRes[2][1] = inL[nip];
        blockRes[2][2] = inSide[nip];

        blockRes[3][0] = inSide[nip];
        blockRes[3][1] = inL[nip];
        blockRes[3][2] = inX[nip];

        blockRes[4][0] = inX[nip];
        blockRes[4][1] = inL[nip];
        blockRes[4][2] = inX[nip];

        Info << "nozzle blockRes file, blockRes.size() = " << blockRes.size() << endl;


        Info << "nozzle meshBlocksFile file" << endl;

        for(label nb = 0; nb < nNozzBlocks; nb++)
        {

            Info << "nozzle nb = " << nb << endl;

            meshBlocksFile << "hex (";
            forAll(blocks[nb], idi)
            {
                meshBlocksFile <<  blocks[nb][idi]  << token::SPACE;
            }
            meshBlocksFile << ")" << token::SPACE

            << portTypes[nip] << token::SPACE
            << "(" << Foam::name(blockRes[nb][0]) << token::SPACE
            << Foam::name(blockRes[nb][1]) << token::SPACE
            << Foam::name(blockRes[nb][2]) << token::SPACE
            << ")" << token::SPACE << "simpleGrading (1 1 1)" << endl;

        }

        {
        /*
            pointsProjectFile << "project 4 6 (cylLiner)" << endl;        
            pointsProjectFile << "project 0 2 (cylLiner)" << endl;        
            pointsProjectFile << "project 1 3 (cylLiner)" << endl;        
            pointsProjectFile << "project 5 7 (cylLiner)" << endl;        
            pointsProjectFile << "project 2 4 (cylLiner)" << endl;        
            pointsProjectFile << "project 3 5 (cylLiner)" << endl;        
        */
        }
 
        {
        /*
            facesProjectFile << "project (2 3 5 4) cylLiner" << endl;        
            facesProjectFile << "project (0 2 3 1) cylLiner" << endl;        
            facesProjectFile << "project (0 2 4 6) cylLiner" << endl;        
            facesProjectFile << "project (4 5 7 6) cylLiner" << endl;        
            facesProjectFile << "project (3 1 7 5) cylLiner" << endl;        
        */
        }
    
        // write boundary faces

        {

                
            injectorInletFacesFile << "(8 10 11 9)" << endl;
            injectorInletFacesFile << "(11 9 15 13)" << endl;
            injectorInletFacesFile << "(12 13 15 14)" << endl;
            injectorInletFacesFile << "(8 10 12 14)" << endl;
            injectorInletFacesFile << "(10 11 13 12)" << endl;
            
            injectorWallFacesFile << "(1 9 15 7)" << endl;
            injectorWallFacesFile << "(6 7 15 14)" << endl;
            injectorWallFacesFile << "(0 8 14 6)" << endl;
            injectorWallFacesFile << "(0 8 9 1)" << endl;
            
            injectorPortFacesFile << "(0 2 3 1)" << endl;            
            injectorPortFacesFile << "(3 1 7 5)" << endl;            
            injectorPortFacesFile << "(4 5 7 6)" << endl;            
            injectorPortFacesFile << "(0 2 4 6)" << endl;            
            injectorPortFacesFile << "(2 3 5 4)" << endl;            
            
            /*                                                
            forAll(inletFaces, facei)
            {
                inletFacesFile << "(" << token::SPACE
                            << inletFaces[facei][0]  << token::SPACE
                            << inletFaces[facei][1]  << token::SPACE
                            << inletFaces[facei][2]  << token::SPACE
                            << inletFaces[facei][3]  << token::SPACE
                            << ")" << endl;
            }

            forAll(inletWallFaces, facei)
            {
                inletWallFacesFile << "(" << token::SPACE
                            << inletWallFaces[facei][0]  << token::SPACE
                            << inletWallFaces[facei][1]  << token::SPACE
                            << inletWallFaces[facei][2]  << token::SPACE
                            << inletWallFaces[facei][3]  << token::SPACE
                            << ")" << endl;
            }

            forAll(inletPortFaces, facei)
            {
                inletPortFacesFile << "(" << token::SPACE
                            << inletPortFaces[facei][0]  << token::SPACE
                            << inletPortFaces[facei][1]  << token::SPACE
                            << inletPortFaces[facei][2]  << token::SPACE
                            << inletPortFaces[facei][3]  << token::SPACE
                            << ")" << endl;

            }
            */
        }

        // create the mesh

        string cmd = "blockMesh -case " ;
        cmd += args.caseName();
        runCommand(cmd, false);

        // rotate the mesh
        cmd = "transformPoints -case ";
        cmd += args.caseName();
        cmd += " -yawPitchRoll '(";
        cmd += Foam::name(rotAngle);
        cmd += " 0 0 )'";
        runCommand(cmd, false);

        if(nip == 0 && !meshPorts)
        {
            bool caseDirExists = dirExist(fullGeometryCaseName);

            if(caseDirExists && !removeCase)
            {
                FatalError << "Case directory " << fullGeometryCaseName << " already exists, remove it before creating a new case" << abort(FatalError) << endl;
            }
            else if(caseDirExists && removeCase)
            {
                cmd = "rm -r " ;
                cmd += fullGeometryCaseName;
                runCommand(cmd, false);
            }

            cmd = "cp -r " ;
            cmd += args.caseName();
            cmd += " ";
            cmd += fullGeometryCaseName;
            runCommand(cmd, false);

        }
        else
        {

            Info << "nip = " << nip << endl;

            cmd = "mergeMeshes -overwrite " ;
            cmd += fullGeometryCaseName;
            cmd += " ";
            cmd += args.caseName();
            runCommand(cmd, false);
        }

    }
}    
