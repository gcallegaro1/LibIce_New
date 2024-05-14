{

    const label nPortsPoints = 56;

    dictionary portsDict(meshParametersDict.subDict("ports"));

    label nIntakePorts(readLabel(portsDict.lookup("nPorts")));
    scalarField intakePortAngles(portsDict.lookup("portAngles"));
    scalarField intakeSwirlAngles(portsDict.lookup("swirlAngles"));

    scalarField iTLengths(portsDict.lookup("TLengths"));
    scalarField iHLengths(portsDict.lookup("HLengths"));
    scalarField iLLengths(portsDict.lookup("LLengths"));
    scalarField iRadii(portsDict.lookup("R"));

    scalarField zOffset(portsDict.lookup("zOffset"));

    labelList inSide(portsDict.lookup("nSide"));
    labelList inX(portsDict.lookup("nX"));
    labelList inY(portsDict.lookup("nY"));

    labelList inL(portsDict.lookup("nL"));

    wordList portTypes(portsDict.lookup("portTypes"));

    vectorField intakePoints(nPortsPoints*nIntakePorts);

    forAll(intakeSwirlAngles, ia)
    {
        intakeSwirlAngles[ia] = constant::mathematical::pi*intakeSwirlAngles[ia]/180.0;
        Info << "Intake swirl = " << intakeSwirlAngles[ia] << endl;
    }


    for(label nip = 0; nip < nIntakePorts; nip++)
    {
        
        Info << "Creating mesh for port " << nip << endl;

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

        scalar curLength = iTLengths[nip];
        scalar curRad = iRadii[nip];
        scalar cos45 = ::sqrt(2.0)/2.0;
        scalar curHeigth = iHLengths[nip];
        scalar cylRadius = (1.0+boreTol)*bore/2.0;

        scalar rotAngle = intakePortAngles[nip];
        

        
        // point blocks

        intakePoints[0] = vector(-0.5*curLength + curRad - curRad*cos45, -cylRadius, -0.5*curHeigth + curRad - curRad*cos45);
        intakePoints[1] = vector(-0.5*curLength + curRad, -cylRadius, -0.5*curHeigth);
        intakePoints[2] = vector(-intakePoints[1].x(), -cylRadius, intakePoints[1].z());
        intakePoints[3] = vector(-intakePoints[0].x(), -cylRadius, intakePoints[0].z());
        intakePoints[4] = vector(-0.5*curLength + 0.5*curRad, -cylRadius, -0.5*curHeigth + 0.5*curRad);
        intakePoints[5] = vector(-0.5*curLength + curRad, -cylRadius, -0.5*curHeigth + 0.5*curRad);;
        intakePoints[6] = vector(-intakePoints[5].x(), -cylRadius, intakePoints[5].z());
        intakePoints[7] = vector(-intakePoints[4].x(), -cylRadius, intakePoints[4].z());
        intakePoints[8] = vector(-0.5*curLength, -cylRadius, -0.5*curHeigth + curRad);
        intakePoints[9] = vector(-0.5*curLength+0.5*curRad, -cylRadius, -0.5*curHeigth + curRad);
        intakePoints[10] = vector(-0.5*curLength+curRad, -cylRadius, -0.5*curHeigth + curRad);
        intakePoints[11] = vector(-intakePoints[10].x(), -cylRadius, intakePoints[10].z());
        intakePoints[12] = vector(-intakePoints[9].x(), -cylRadius, intakePoints[9].z());
        intakePoints[13] = vector(-intakePoints[8].x(), -cylRadius, intakePoints[8].z());
        intakePoints[14] = vector(-0.5*curLength, -cylRadius, 0.5*curHeigth - curRad);
        intakePoints[15] = vector(-0.5*curLength+0.5*curRad, -cylRadius, 0.5*curHeigth - curRad);
        intakePoints[16] = vector(-0.5*curLength+curRad, -cylRadius, 0.5*curHeigth - curRad);
        intakePoints[17] = vector(-intakePoints[16].x(), -cylRadius, intakePoints[16].z());
        intakePoints[18] = vector(-intakePoints[15].x(), -cylRadius, intakePoints[15].z());
        intakePoints[19] = vector(-intakePoints[14].x(), -cylRadius, intakePoints[14].z());
        intakePoints[20] = vector(intakePoints[4].x(), intakePoints[4].y(), -intakePoints[4].z());
        intakePoints[21] = vector(intakePoints[5].x(), intakePoints[5].y(), -intakePoints[5].z());;
        intakePoints[22] = vector(intakePoints[6].x(), intakePoints[6].y(), -intakePoints[6].z());;
        intakePoints[23] = vector(intakePoints[7].x(), intakePoints[7].y(), -intakePoints[7].z());;
        intakePoints[24] = vector(intakePoints[0].x(), intakePoints[0].y(), -intakePoints[0].z());
        intakePoints[25] = vector(intakePoints[1].x(), intakePoints[1].y(), -intakePoints[1].z());;
        intakePoints[26] = vector(intakePoints[2].x(), intakePoints[2].y(), -intakePoints[2].z());
        intakePoints[27] = vector(intakePoints[3].x(), intakePoints[3].y(), -intakePoints[3].z());;

        for(label npi = nPortsPoints/2 ; npi < nPortsPoints; npi++)
        {
            intakePoints[npi] = intakePoints[npi-nPortsPoints/2] ;
            intakePoints[npi].y() -= iLLengths[nip] ;
        }

        Info << "1" << endl;
        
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
        
        Info << "2" << endl;

        for(label npi = 0 ; npi < nPortsPoints; npi++)
        {
            //Info << "npi = " << npi << ", x = " << intakePoints[npi + nPortsPoints*nip].x() << ", y = " << intakePoints[npi + nPortsPoints*nip].y() << ", z = " << intakePoints[npi + nPortsPoints*nip].z() << endl;
            //Info << intakePoints[npi].x() << "\t" << intakePoints[npi].y() << "\t" << intakePoints[npi].z() << endl;
        }

        // adapt front surface to the cylinder bore

        for(label npi = 0 ; npi < nPortsPoints/2; npi++)
        {
            intakePoints[npi].y() = -::sqrt(sqr(cylRadius) - sqr(intakePoints[npi].x())) ;
        }

        Info << "3" << endl;
        
        Info << "ports adaptation to cylinder" << endl;
        /*
        for(label npi = 0 ; npi < nPortsPoints; npi++)
        {
            //Info << "npi = " << npi << ", x = " << intakePoints[npi + nPortsPoints*nip].x() << ", y = " << intakePoints[npi + nPortsPoints*nip].y() << ", z = " << intakePoints[npi + nPortsPoints*nip].z() << endl;
            Info << intakePoints[npi + nPortsPoints*nip].x() << "\t" << intakePoints[npi + nPortsPoints*nip].y() << "\t" << intakePoints[npi + nPortsPoints*nip].z() << endl;
        }
        */

        Info << "ports swirl " << endl;

        Info << "ports rotation" << endl;

        vector ip38 = intakePoints[38];
        vector ip44 = intakePoints[44];

        /*
        intakePoints[28] = vector(intakePoints[28].x()*::cos(intakeSwirlAngles[nip]),intakePoints[28].y()+intakePoints[28].x()*::sin(intakeSwirlAngles[nip]),intakePoints[28].z());
        intakePoints[29] = vector(intakePoints[29].x()*::cos(intakeSwirlAngles[nip]),intakePoints[29].y()+intakePoints[29].x()*::sin(intakeSwirlAngles[nip]),intakePoints[29].z());
        intakePoints[30] = vector(intakePoints[30].x()*::cos(intakeSwirlAngles[nip]),intakePoints[30].y()+intakePoints[30].x()*::sin(intakeSwirlAngles[nip]),intakePoints[30].z());
        intakePoints[31] = vector(intakePoints[31].x()*::cos(intakeSwirlAngles[nip]),intakePoints[31].y()+intakePoints[31].x()*::sin(intakeSwirlAngles[nip]),intakePoints[31].z());
        intakePoints[32] = vector(intakePoints[32].x()*::cos(intakeSwirlAngles[nip]),intakePoints[32].y()+intakePoints[32].x()*::sin(intakeSwirlAngles[nip]),intakePoints[32].z());
        intakePoints[33] = vector(intakePoints[33].x()*::cos(intakeSwirlAngles[nip]),intakePoints[33].y()+intakePoints[33].x()*::sin(intakeSwirlAngles[nip]),intakePoints[33].z());
        intakePoints[34] = vector(intakePoints[34].x()*::cos(intakeSwirlAngles[nip]),intakePoints[34].y()+intakePoints[34].x()*::sin(intakeSwirlAngles[nip]),intakePoints[34].z());
        intakePoints[35] = vector(intakePoints[35].x()*::cos(intakeSwirlAngles[nip]),intakePoints[35].y()+intakePoints[35].x()*::sin(intakeSwirlAngles[nip]),intakePoints[35].z());
        intakePoints[36] = vector(intakePoints[36].x()*::cos(intakeSwirlAngles[nip]),intakePoints[36].y()+intakePoints[36].x()*::sin(intakeSwirlAngles[nip]),intakePoints[36].z());
        intakePoints[37] = vector(intakePoints[37].x()*::cos(intakeSwirlAngles[nip]),intakePoints[37].y()+intakePoints[37].x()*::sin(intakeSwirlAngles[nip]),intakePoints[37].z());
        intakePoints[38] = vector(intakePoints[38].x()*::cos(intakeSwirlAngles[nip]),intakePoints[38].y()+intakePoints[38].x()*::sin(intakeSwirlAngles[nip]),intakePoints[38].z());
        intakePoints[39] = vector(intakePoints[39].x()*::cos(intakeSwirlAngles[nip]),intakePoints[39].y()+intakePoints[39].x()*::sin(intakeSwirlAngles[nip]),intakePoints[39].z());
        intakePoints[40] = vector(intakePoints[40].x()*::cos(intakeSwirlAngles[nip]),intakePoints[40].y()+intakePoints[40].x()*::sin(intakeSwirlAngles[nip]),intakePoints[40].z());
        intakePoints[41] = vector(intakePoints[41].x()*::cos(intakeSwirlAngles[nip]),intakePoints[41].y()+intakePoints[41].x()*::sin(intakeSwirlAngles[nip]),intakePoints[41].z());
        intakePoints[42] = vector(intakePoints[42].x()*::cos(intakeSwirlAngles[nip]),intakePoints[42].y()+intakePoints[42].x()*::sin(intakeSwirlAngles[nip]),intakePoints[42].z());
        intakePoints[43] = vector(intakePoints[43].x()*::cos(intakeSwirlAngles[nip]),intakePoints[43].y()+intakePoints[43].x()*::sin(intakeSwirlAngles[nip]),intakePoints[43].z());
        intakePoints[44] = vector(intakePoints[44].x()*::cos(intakeSwirlAngles[nip]),intakePoints[44].y()+intakePoints[44].x()*::sin(intakeSwirlAngles[nip]),intakePoints[44].z());
        intakePoints[45] = vector(intakePoints[45].x()*::cos(intakeSwirlAngles[nip]),intakePoints[45].y()+intakePoints[45].x()*::sin(intakeSwirlAngles[nip]),intakePoints[45].z());
        intakePoints[46] = vector(intakePoints[46].x()*::cos(intakeSwirlAngles[nip]),intakePoints[46].y()+intakePoints[46].x()*::sin(intakeSwirlAngles[nip]),intakePoints[46].z());
        intakePoints[47] = vector(intakePoints[47].x()*::cos(intakeSwirlAngles[nip]),intakePoints[47].y()+intakePoints[47].x()*::sin(intakeSwirlAngles[nip]),intakePoints[47].z());
        intakePoints[48] = vector(intakePoints[48].x()*::cos(intakeSwirlAngles[nip]),intakePoints[48].y()+intakePoints[48].x()*::sin(intakeSwirlAngles[nip]),intakePoints[48].z());
        intakePoints[49] = vector(intakePoints[49].x()*::cos(intakeSwirlAngles[nip]),intakePoints[49].y()+intakePoints[49].x()*::sin(intakeSwirlAngles[nip]),intakePoints[49].z());
        intakePoints[50] = vector(intakePoints[50].x()*::cos(intakeSwirlAngles[nip]),intakePoints[50].y()+intakePoints[50].x()*::sin(intakeSwirlAngles[nip]),intakePoints[50].z());
        intakePoints[51] = vector(intakePoints[51].x()*::cos(intakeSwirlAngles[nip]),intakePoints[51].y()+intakePoints[51].x()*::sin(intakeSwirlAngles[nip]),intakePoints[51].z());
        intakePoints[52] = vector(intakePoints[52].x()*::cos(intakeSwirlAngles[nip]),intakePoints[52].y()+intakePoints[52].x()*::sin(intakeSwirlAngles[nip]),intakePoints[52].z());
        intakePoints[53] = vector(intakePoints[53].x()*::cos(intakeSwirlAngles[nip]),intakePoints[53].y()+intakePoints[53].x()*::sin(intakeSwirlAngles[nip]),intakePoints[53].z());
        intakePoints[54] = vector(intakePoints[54].x()*::cos(intakeSwirlAngles[nip]),intakePoints[54].y()+intakePoints[54].x()*::sin(intakeSwirlAngles[nip]),intakePoints[54].z());
        intakePoints[55] = vector(intakePoints[55].x()*::cos(intakeSwirlAngles[nip]),intakePoints[55].y()+intakePoints[55].x()*::sin(intakeSwirlAngles[nip]),intakePoints[55].z());
        */


        Info << "ports translation" << endl;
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

        forAll(pointsToProject, pointi)
        {
            pointsProjectFile   <<   "project" << token::SPACE
                            <<  pointsToProject[pointi][0] << token::SPACE
                            <<  pointsToProject[pointi][1] << token::SPACE
                            << "(cylLiner)" << endl;
        }

        // arcs

        labelList arc0(8*2);
        labelList arc1(8*2);

        arc0[0] = (8);
        arc0[1] = (0);
        arc0[2] = (2);
        arc0[3] = (3);
        arc0[4] = (14);
        arc0[5] = (24);
        arc0[6] = (26);
        arc0[7] = (27);

        arc1[0] = (0);
        arc1[1] = (1);
        arc1[2] = (3);
        arc1[3] = (13);
        arc1[4] = (24);
        arc1[5] = (25);
        arc1[6] = (27);
        arc1[7] = (19);

        label arcSize = arc0.size();

        for(label arci = arcSize/2; arci < arcSize; arci++)
        {
            arc0[arci] = (arc0[arci-arcSize/2]+nPortsPoints/2);
        }
        for(label arci = arcSize/2; arci < arcSize; arci++)
        {
             arc1[arci] = (arc1[arci-arcSize/2]+nPortsPoints/2);
        }

        vectorField arcRadii(arc0.size(), vector::zero);
        label nArcs = arcRadii.size();

        //forAll(arcRadii, ri)
        {
            scalar px = curRad*::cos(1.0*constant::mathematical::pi/8.0);
            scalar pz = curRad*::sin(1.0*constant::mathematical::pi/8.0);
            arcRadii[0].x() = intakePoints[10].x() - px;
            arcRadii[0].z() = intakePoints[10].z() - pz;
            arcRadii[0].y() = intakePoints[10].y();

            px = curRad*::cos(3.0*constant::mathematical::pi/8.0);
            pz = curRad*::sin(3.0*constant::mathematical::pi/8.0);
            arcRadii[1].x() = intakePoints[10].x() - px;
            arcRadii[1].z() = intakePoints[10].z() - pz;
            arcRadii[1].y() = intakePoints[10].y();

            arcRadii[2].x() = -arcRadii[1].x();
            arcRadii[2].y() = arcRadii[1].y();
            arcRadii[2].z() = arcRadii[1].z();

            arcRadii[3].x() = -arcRadii[0].x();
            arcRadii[3].y() = arcRadii[0].y();
            arcRadii[3].z() = arcRadii[0].z();

            px = curRad*::cos(1.0*constant::mathematical::pi/8.0);
            pz = curRad*::sin(1.0*constant::mathematical::pi/8.0);
            arcRadii[4].x() = intakePoints[16].x() - px;
            arcRadii[4].z() = intakePoints[16].z() + pz;
            arcRadii[4].y() = intakePoints[16].y();

            px = curRad*::cos(3.0*constant::mathematical::pi/8.0);
            pz = curRad*::sin(3.0*constant::mathematical::pi/8.0);
            arcRadii[5].x() = intakePoints[16].x() - px;
            arcRadii[5].z() = intakePoints[16].z() + pz;
            arcRadii[5].y() = intakePoints[16].y();

            arcRadii[6].x() = -arcRadii[5].x();
            arcRadii[6].y() = arcRadii[5].y();
            arcRadii[6].z() = arcRadii[5].z();

            arcRadii[7].x() = -arcRadii[4].x();
            arcRadii[7].y() = arcRadii[4].y();
            arcRadii[7].z() = arcRadii[4].z();

            // new points

            scalar deltaX = curLength  * ::tan(intakeSwirlAngles[nip]);

            px = curRad*::cos(1.0*constant::mathematical::pi/8.0);
            pz = curRad*::sin(1.0*constant::mathematical::pi/8.0);
            arcRadii[0+nArcs/2].x() = ip38.x() - px;
            arcRadii[0+nArcs/2].z() = ip38.z() - pz;
            arcRadii[0+nArcs/2].y() = ip38.y();


            px = curRad*::cos(3.0*constant::mathematical::pi/8.0);
            pz = curRad*::sin(3.0*constant::mathematical::pi/8.0);
            arcRadii[1+nArcs/2].x() = ip38.x() - px;
            arcRadii[1+nArcs/2].z() = ip38.z() - pz;
            arcRadii[1+nArcs/2].y() = ip38.y();

            arcRadii[2+nArcs/2].x() = -arcRadii[1+nArcs/2].x();
            arcRadii[2+nArcs/2].y() = arcRadii[1+nArcs/2].y();
            arcRadii[2+nArcs/2].z() = arcRadii[1+nArcs/2].z();

            arcRadii[3+nArcs/2].x() = -arcRadii[0+nArcs/2].x();
            arcRadii[3+nArcs/2].y() = arcRadii[0+nArcs/2].y();
            arcRadii[3+nArcs/2].z() = arcRadii[0+nArcs/2].z();


            px = curRad*::cos(1.0*constant::mathematical::pi/8.0);
            pz = curRad*::sin(1.0*constant::mathematical::pi/8.0);
            arcRadii[4+nArcs/2].x() = ip44.x() - px;
            arcRadii[4+nArcs/2].z() = ip44.z() + pz;
            arcRadii[4+nArcs/2].y() = ip44.y();

            px = curRad*::cos(3.0*constant::mathematical::pi/8.0);
            pz = curRad*::sin(3.0*constant::mathematical::pi/8.0);
            arcRadii[5+nArcs/2].x() = ip44.x() - px;
            arcRadii[5+nArcs/2].z() = ip44.z() + pz;
            arcRadii[5+nArcs/2].y() = ip44.y();

            arcRadii[6+nArcs/2].x() = -arcRadii[5+nArcs/2].x();
            arcRadii[6+nArcs/2].y() = arcRadii[5+nArcs/2].y();
            arcRadii[6+nArcs/2].z() = arcRadii[5+nArcs/2].z();

            arcRadii[7+nArcs/2].x() = -arcRadii[4+nArcs/2].x();
            arcRadii[7+nArcs/2].y() = arcRadii[4+nArcs/2].y();
            arcRadii[7+nArcs/2].z() = arcRadii[4+nArcs/2].z();

            /*
            arcRadii[0+nArcs/2] = vector(arcRadii[0+nArcs/2].x()*::cos(intakeSwirlAngles[nip]),arcRadii[0+nArcs/2].y()+arcRadii[0+nArcs/2].x()*::sin(intakeSwirlAngles[nip]),arcRadii[0+nArcs/2].z());
            arcRadii[1+nArcs/2] = vector(arcRadii[1+nArcs/2].x()*::cos(intakeSwirlAngles[nip]),arcRadii[1+nArcs/2].y()+arcRadii[1+nArcs/2].x()*::sin(intakeSwirlAngles[nip]),arcRadii[1+nArcs/2].z());
            arcRadii[2+nArcs/2] = vector(arcRadii[2+nArcs/2].x()*::cos(intakeSwirlAngles[nip]),arcRadii[2+nArcs/2].y()+arcRadii[2+nArcs/2].x()*::sin(intakeSwirlAngles[nip]),arcRadii[2+nArcs/2].z());
            arcRadii[3+nArcs/2] = vector(arcRadii[3+nArcs/2].x()*::cos(intakeSwirlAngles[nip]),arcRadii[3+nArcs/2].y()+arcRadii[3+nArcs/2].x()*::sin(intakeSwirlAngles[nip]),arcRadii[3+nArcs/2].z());
            arcRadii[4+nArcs/2] = vector(arcRadii[4+nArcs/2].x()*::cos(intakeSwirlAngles[nip]),arcRadii[4+nArcs/2].y()+arcRadii[4+nArcs/2].x()*::sin(intakeSwirlAngles[nip]),arcRadii[4+nArcs/2].z());
            arcRadii[5+nArcs/2] = vector(arcRadii[5+nArcs/2].x()*::cos(intakeSwirlAngles[nip]),arcRadii[5+nArcs/2].y()+arcRadii[5+nArcs/2].x()*::sin(intakeSwirlAngles[nip]),arcRadii[5+nArcs/2].z());
            arcRadii[6+nArcs/2] = vector(arcRadii[6+nArcs/2].x()*::cos(intakeSwirlAngles[nip]),arcRadii[6+nArcs/2].y()+arcRadii[6+nArcs/2].x()*::sin(intakeSwirlAngles[nip]),arcRadii[6+nArcs/2].z());
            arcRadii[7+nArcs/2] = vector(arcRadii[7+nArcs/2].x()*::cos(intakeSwirlAngles[nip]),arcRadii[7+nArcs/2].y()+arcRadii[7+nArcs/2].x()*::sin(intakeSwirlAngles[nip]),arcRadii[7+nArcs/2].z());
            */

            arcRadii[0+nArcs/2].x() += deltaX;
            arcRadii[1+nArcs/2].x() += deltaX;
            arcRadii[2+nArcs/2].x() += deltaX;
            arcRadii[3+nArcs/2].x() += deltaX;
            arcRadii[4+nArcs/2].x() += deltaX;
            arcRadii[5+nArcs/2].x() += deltaX;
            arcRadii[6+nArcs/2].x() += deltaX;
            arcRadii[7+nArcs/2].x() += deltaX;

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

        // blocks

        Info << "block 1" << endl;

        PtrList<labelList> blocks(nBlocks);

        for(label  nb = 0; nb < nBlocks; nb++)
        {
            blocks.set
            (
                nb,
                new labelList(8)
            );
        }
        Info << "block 2" << endl;

        // block 0

        blocks[0][3] = 0;
        blocks[0][2] = 1;
        blocks[0][0] = blocks[0][3] + nPortsPoints/2;
        blocks[0][1] = blocks[0][2] + nPortsPoints/2;

        blocks[0][7] = 4;
        blocks[0][6] = 5;
        blocks[0][4] = blocks[0][7] + nPortsPoints/2;
        blocks[0][5] = blocks[0][6] + nPortsPoints/2;

        // block 1

        blocks[1][3] = 1;
        blocks[1][2] = 2;
        blocks[1][0] = blocks[1][3] + nPortsPoints/2;
        blocks[1][1] = blocks[1][2] + nPortsPoints/2;

        blocks[1][7] = 5;
        blocks[1][6] = 6;
        blocks[1][4] = blocks[1][7] + nPortsPoints/2;
        blocks[1][5] = blocks[1][6] + nPortsPoints/2;

        // block 2
        blocks[2][3] = 2;
        blocks[2][2] = 3;
        blocks[2][0] = blocks[2][3] + nPortsPoints/2;
        blocks[2][1] = blocks[2][2] + nPortsPoints/2;

        blocks[2][7] = 6;
        blocks[2][6] = 7;
        blocks[2][4] = blocks[2][7] + nPortsPoints/2;
        blocks[2][5] = blocks[2][6] + nPortsPoints/2;

        // block 3

        blocks[3][3] = 0;
        blocks[3][2] = 4;
        blocks[3][0] = blocks[3][3] + nPortsPoints/2;
        blocks[3][1] = blocks[3][2] + nPortsPoints/2;

        blocks[3][7] = 8;
        blocks[3][6] = 9;
        blocks[3][4] = blocks[3][7] + nPortsPoints/2;
        blocks[3][5] = blocks[3][6] + nPortsPoints/2;


        // block 4

        blocks[4][3] = 4;
        blocks[4][2] = 5;
        blocks[4][0] = blocks[4][3] + nPortsPoints/2;
        blocks[4][1] = blocks[4][2] + nPortsPoints/2;

        blocks[4][7] = 9;
        blocks[4][6] = 10;
        blocks[4][4] = blocks[4][7] + nPortsPoints/2;
        blocks[4][5] = blocks[4][6] + nPortsPoints/2;


        blocks[5][3] = 5;
        blocks[5][2] = 6;
        blocks[5][0] = blocks[5][3] + nPortsPoints/2;
        blocks[5][1] = blocks[5][2] + nPortsPoints/2;

        blocks[5][7] = 10;
        blocks[5][6] = 11;
        blocks[5][4] = blocks[5][7] + nPortsPoints/2;
        blocks[5][5] = blocks[5][6] + nPortsPoints/2;


        blocks[6][3] = 6;
        blocks[6][2] = 7;
        blocks[6][0] = blocks[6][3] + nPortsPoints/2;
        blocks[6][1] = blocks[6][2] + nPortsPoints/2;

        blocks[6][7] = 11;
        blocks[6][6] = 12;
        blocks[6][4] = blocks[6][7] + nPortsPoints/2;
        blocks[6][5] = blocks[6][6] + nPortsPoints/2;

        blocks[7][3] = 7;
        blocks[7][2] = 3;
        blocks[7][0] = blocks[7][3] + nPortsPoints/2;
        blocks[7][1] = blocks[7][2] + nPortsPoints/2;

        blocks[7][7] = 12;
        blocks[7][6] = 13;
        blocks[7][4] = blocks[7][7] + nPortsPoints/2;
        blocks[7][5] = blocks[7][6] + nPortsPoints/2;

        blocks[8][3] = 8;
        blocks[8][2] = 9;
        blocks[8][0] = blocks[8][3] + nPortsPoints/2;
        blocks[8][1] = blocks[8][2] + nPortsPoints/2;

        blocks[8][7] = 14;
        blocks[8][6] = 15;
        blocks[8][4] = blocks[8][7] + nPortsPoints/2;
        blocks[8][5] = blocks[8][6] + nPortsPoints/2;

        blocks[9][3] = 9;
        blocks[9][2] = 10;
        blocks[9][0] = blocks[9][3] + nPortsPoints/2;
        blocks[9][1] = blocks[9][2] + nPortsPoints/2;

        blocks[9][7] = 15;
        blocks[9][6] = 16;
        blocks[9][4] = blocks[9][7] + nPortsPoints/2;
        blocks[9][5] = blocks[9][6] + nPortsPoints/2;

        blocks[10][3] = 10;
        blocks[10][2] = 11;
        blocks[10][0] = blocks[10][3] + nPortsPoints/2;
        blocks[10][1] = blocks[10][2] + nPortsPoints/2;

        blocks[10][7] = 16;
        blocks[10][6] = 17;
        blocks[10][4] = blocks[10][7] + nPortsPoints/2;
        blocks[10][5] = blocks[10][6] + nPortsPoints/2;

        blocks[11][3] = 11;
        blocks[11][2] = 12;
        blocks[11][0] = blocks[11][3] + nPortsPoints/2;
        blocks[11][1] = blocks[11][2] + nPortsPoints/2;

        blocks[11][7] = 17;
        blocks[11][6] = 18;
        blocks[11][4] = blocks[11][7] + nPortsPoints/2;
        blocks[11][5] = blocks[11][6] + nPortsPoints/2;


        blocks[12][3] = 12;
        blocks[12][2] = 13;
        blocks[12][0] = blocks[12][3] + nPortsPoints/2;
        blocks[12][1] = blocks[12][2] + nPortsPoints/2;

        blocks[12][7] = 18;
        blocks[12][6] = 19;
        blocks[12][4] = blocks[12][7] + nPortsPoints/2;
        blocks[12][5] = blocks[12][6] + nPortsPoints/2;

        blocks[13][3] = 14;
        blocks[13][2] = 15;
        blocks[13][0] = blocks[13][3] + nPortsPoints/2;
        blocks[13][1] = blocks[13][2] + nPortsPoints/2;

        blocks[13][7] = 24;
        blocks[13][6] = 20;
        blocks[13][4] = blocks[13][7] + nPortsPoints/2;
        blocks[13][5] = blocks[13][6] + nPortsPoints/2;

        blocks[14][3] = 15;
        blocks[14][2] = 16;
        blocks[14][0] = blocks[14][3] + nPortsPoints/2;
        blocks[14][1] = blocks[14][2] + nPortsPoints/2;

        blocks[14][7] = 20;
        blocks[14][6] = 21;
        blocks[14][4] = blocks[14][7] + nPortsPoints/2;
        blocks[14][5] = blocks[14][6] + nPortsPoints/2;

        blocks[15][3] = 16;
        blocks[15][2] = 17;
        blocks[15][0] = blocks[15][3] + nPortsPoints/2;
        blocks[15][1] = blocks[15][2] + nPortsPoints/2;

        blocks[15][7] = 21;
        blocks[15][6] = 22;
        blocks[15][4] = blocks[15][7] + nPortsPoints/2;
        blocks[15][5] = blocks[15][6] + nPortsPoints/2;

        blocks[16][3] = 17;
        blocks[16][2] = 18;
        blocks[16][0] = blocks[16][3] + nPortsPoints/2;
        blocks[16][1] = blocks[16][2] + nPortsPoints/2;

        blocks[16][7] = 22;
        blocks[16][6] = 23;
        blocks[16][4] = blocks[16][7] + nPortsPoints/2;
        blocks[16][5] = blocks[16][6] + nPortsPoints/2;

        blocks[17][3] = 18;
        blocks[17][2] = 19;
        blocks[17][0] = blocks[17][3] + nPortsPoints/2;
        blocks[17][1] = blocks[17][2] + nPortsPoints/2;

        blocks[17][7] = 23;
        blocks[17][6] = 27;
        blocks[17][4] = blocks[17][7] + nPortsPoints/2;
        blocks[17][5] = blocks[17][6] + nPortsPoints/2;

        blocks[18][3] = 20;
        blocks[18][2] = 21;
        blocks[18][0] = blocks[18][3] + nPortsPoints/2;
        blocks[18][1] = blocks[18][2] + nPortsPoints/2;

        blocks[18][7] = 24;
        blocks[18][6] = 25;
        blocks[18][4] = blocks[18][7] + nPortsPoints/2;
        blocks[18][5] = blocks[18][6] + nPortsPoints/2;


        blocks[19][3] = 21;
        blocks[19][2] = 22;
        blocks[19][0] = blocks[19][3] + nPortsPoints/2;
        blocks[19][1] = blocks[19][2] + nPortsPoints/2;

        blocks[19][7] = 25;
        blocks[19][6] = 26;
        blocks[19][4] = blocks[19][7] + nPortsPoints/2;
        blocks[19][5] = blocks[19][6] + nPortsPoints/2;


        blocks[20][3] = 22;
        blocks[20][2] = 23;
        blocks[20][0] = blocks[20][3] + nPortsPoints/2;
        blocks[20][1] = blocks[20][2] + nPortsPoints/2;

        blocks[20][7] = 26;
        blocks[20][6] = 27;
        blocks[20][4] = blocks[20][7] + nPortsPoints/2;
        blocks[20][5] = blocks[20][6] + nPortsPoints/2;

        Info << "end blocks" << endl;


        List<labelList> blockRes(nBlocks);

        for(label  nb = 0; nb < nBlocks; nb++)
        {
            Info << "blockRes append, nb = " << nb << endl;
            blockRes[nb] = ( labelList(3, 0));
        }

        Info << "blockRes 1" << endl;

        blockRes[0][0] = inSide[nip];
        blockRes[0][1] = inL[nip];
        blockRes[0][2] = inSide[nip];

        blockRes[1][0] = inX[nip];
        blockRes[1][1] = inL[nip];
        blockRes[1][2] = inSide[nip];

        blockRes[2][0] = inSide[nip];
        blockRes[2][1] = inL[nip];
        blockRes[2][2] = inSide[nip];

        blockRes[3][0] = inSide[nip];
        blockRes[3][1] = inL[nip];
        blockRes[3][2] = inSide[nip];

        blockRes[4][0] = inSide[nip];
        blockRes[4][1] = inL[nip];
        blockRes[4][2] = inSide[nip];

        blockRes[5][0] = inX[nip];
        blockRes[5][1] = inL[nip];
        blockRes[5][2] = inSide[nip];

        blockRes[6][0] = inSide[nip];
        blockRes[6][1] = inL[nip];
        blockRes[6][2] = inSide[nip];

        blockRes[7][0] = inSide[nip];
        blockRes[7][1] = inL[nip];
        blockRes[7][2] = inSide[nip];

        blockRes[8][0] = inSide[nip];
        blockRes[8][1] = inL[nip];
        blockRes[8][2] = inY[nip];

        blockRes[9][0] = inSide[nip];
        blockRes[9][1] = inL[nip];
        blockRes[9][2] = inY[nip];

        blockRes[10][0] = inX[nip];
        blockRes[10][1] = inL[nip];
        blockRes[10][2] = inY[nip];

        blockRes[11][0] = inSide[nip];
        blockRes[11][1] = inL[nip];
        blockRes[11][2] = inY[nip];

        blockRes[12][0] = inSide[nip];
        blockRes[12][1] = inL[nip];
        blockRes[12][2] = inY[nip];

        blockRes[13][0] = inSide[nip];
        blockRes[13][1] = inL[nip];
        blockRes[13][2] = inSide[nip];

        blockRes[14][0] = inSide[nip];
        blockRes[14][1] = inL[nip];
        blockRes[14][2] = inSide[nip];

        blockRes[15][0] = inX[nip];
        blockRes[15][1] = inL[nip];
        blockRes[15][2] = inSide[nip];

        blockRes[16][0] = inSide[nip];
        blockRes[16][1] = inL[nip];
        blockRes[16][2] = inSide[nip];

        blockRes[17][0] = inSide[nip];
        blockRes[17][1] = inL[nip];
        blockRes[17][2] = inSide[nip];

        blockRes[18][0] = inSide[nip];
        blockRes[18][1] = inL[nip];
        blockRes[18][2] = inSide[nip];

        blockRes[19][0] = inX[nip];
        blockRes[19][1] = inL[nip];
        blockRes[19][2] = inSide[nip];

        blockRes[20][0] = inSide[nip];
        blockRes[20][1] = inL[nip];
        blockRes[20][2] = inSide[nip];

        Info << "blockRes file, blockRes.size() = " << blockRes.size() << endl;


        Info << "meshBlocksFile file" << endl;

        for(label nb = 0; nb < nBlocks; nb++)
        {

            Info << "nb = " << nb << endl;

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

        // write boundary faces

        if(portTypes[nip] == "intake")
        {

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
        }
        else if(portTypes[nip] == "exhaust")
        {

            forAll(inletFaces, facei)
            {
                exhaustFacesFile << "(" << token::SPACE
                            << inletFaces[facei][0]  << token::SPACE
                            << inletFaces[facei][1]  << token::SPACE
                            << inletFaces[facei][2]  << token::SPACE
                            << inletFaces[facei][3]  << token::SPACE
                            << ")" << endl;
            }

            forAll(inletWallFaces, facei)
            {
                exhaustWallFacesFile << "(" << token::SPACE
                            << inletWallFaces[facei][0]  << token::SPACE
                            << inletWallFaces[facei][1]  << token::SPACE
                            << inletWallFaces[facei][2]  << token::SPACE
                            << inletWallFaces[facei][3]  << token::SPACE
                            << ")" << endl;
            }

            forAll(inletPortFaces, facei)
            {
                exhaustPortFacesFile << "(" << token::SPACE
                            << inletPortFaces[facei][0]  << token::SPACE
                            << inletPortFaces[facei][1]  << token::SPACE
                            << inletPortFaces[facei][2]  << token::SPACE
                            << inletPortFaces[facei][3]  << token::SPACE
                            << ")" << endl;

            }
        }
        else
        {
            FatalErrorIn("Unknown port type ") << portTypes[nip] << abort(FatalError);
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

        if(nip == 0)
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
