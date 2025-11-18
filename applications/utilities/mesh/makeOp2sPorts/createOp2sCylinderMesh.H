if(meshCylinder)
{

    Info << "Creating cylinder mesh" <<  endl;

    scalar compressionRatio((meshParametersDict.lookupOrDefault("compressionRatio", 1)));
    scalar cylAR(meshParametersDict.lookupOrDefault("cylAR", 1));
    label nXYCyl(meshParametersDict.lookupOrDefault("nXYCyl", 1));
    label nSideCyl(meshParametersDict.lookupOrDefault("nSideCyl", 1));
    label nZCyl(meshParametersDict.lookupOrDefault("nZCyl", 1));
    label nZLayer(meshParametersDict.lookupOrDefault("nZLayer", 1));
    scalar linerAR(meshParametersDict.lookupOrDefault("linerAR", 1));

    OFstream meshPointsFile(path/"constant"/"portsPoints");
    OFstream arcFile(path/"constant"/"portsArcs");
    OFstream meshBlocksFile(path/"constant"/"portsBlocks");
    OFstream pointsProjectFile(path/"constant"/"pointsProject");

    OFstream inletFacesFile(path/"constant"/"inletFaces");
    OFstream inletWallFacesFile(path/"constant"/"inletWalls");
    OFstream inletPortFacesFile(path/"constant"/"inletPorts");

    OFstream exhaustFacesFile(path/"constant"/"exhaustFaces");
    OFstream exhaustWallFacesFile(path/"constant"/"exhaustWalls");
    OFstream exhaustPortFacesFile(path/"constant"/"exhaustPorts");

    OFstream piston1FacesFile(path/"constant"/"piston1Faces");
    OFstream piston2FacesFile(path/"constant"/"piston2Faces");
    OFstream linerFacesFile(path/"constant"/"linerFaces");

    scalar cylArea = constant::mathematical::pi*sqr(bore)/4; //GGG 
    scalar displ = cylArea*stroke*2; //GGG 
    scalar Vmin = displ/(compressionRatio-1);
    scalar hTot = Vmin / cylArea;

    Info << "hTot = " << hTot << endl;

    scalar hLiner = hTot / (2.0 * linerAR + 1);
    scalar hPistonLayer = linerAR*hLiner;

    Info << "hTot = " << hTot  << ", sum = " << hLiner+2.0*hPistonLayer << endl;

    ///////////////////////////////// UNIMORE MODIFIED /////////////////////////////////
    
    scalar r_man = 0.045;
    scalar l_biella = 0.16;
    scalar x_Vmin = 0.00692307692307692;
    scalar lambda_engine = r_man/l_biella;
    Info<<"Lambda engine = "<<lambda_engine<<endl;

    scalar angleDeg = 350.000000;
    scalar angleRad = angleDeg/180.000000*constant::mathematical::pi;
    Info<<"ANGOLO 350 IN RADIANTI = "<<angleRad<<endl;
    scalar hPistMin_intake_Shifted = r_man*(1-Foam::cos(350.000000/180.000000*constant::mathematical::pi)+1/lambda_engine*(1-std::sqrt(1-std::pow((lambda_engine*Foam::sin(350.000000/180.000000*constant::mathematical::pi)),2)))) + x_Vmin;
    Info<<"Valore piston intake at Vmin = "<<hPistMin_intake_Shifted<<"\n"<<endl;

    Info<<"valore coseno di 350 = "<<Foam::cos(350.000000/180.000000*constant::mathematical::pi)<<endl;
    Info<<"valore seno di 350 = "<<Foam::sin(350.000000/180.000000*constant::mathematical::pi)<<endl;



    //////////////////////////////////////////////////////

    scalar hLF = hLiner/2.0;
    scalar hPistMin = hLF+hPistonLayer; //GGG

    vectorField points(8*4, vector::zero);

    points[0].x() = -bore/4.0 * ::sqrt(2);
    points[0].y() = -bore/4.0 * ::sqrt(2);
    points[0].z() = -hPistMin;

    points[1].x() = bore/4.0 * ::sqrt(2);
    points[1].y() = -bore/4.0 * ::sqrt(2);
    points[1].z() = -hPistMin;

    points[2].x() = -bore/2.0 / cylAR ;
    points[2].y() = -bore/2.0 / cylAR ;
    points[2].z() = -hPistMin;

    points[3].x() = bore/2.0 / cylAR ;
    points[3].y() = -bore/2.0 / cylAR ;
    points[3].z() = -hPistMin;

    points[4].x() = -bore/2.0 / cylAR ;
    points[4].y() = bore/2.0 / cylAR ;
    points[4].z() = -hPistMin;

    points[5].x() = bore/2.0 / cylAR ;
    points[5].y() = bore/2.0 / cylAR ;
    points[5].z() = -hPistMin;

    points[6].x() = -bore/4.0 * ::sqrt(2);
    points[6].y() = bore/4.0 * ::sqrt(2);
    points[6].z() = -hPistMin;

    points[7].x() = bore/4.0 * ::sqrt(2);
    points[7].y() = bore/4.0 * ::sqrt(2);
    points[7].z() = -hPistMin;

    scalarField hCylMesh(4);
    hCylMesh[0] = -hPistMin;
    hCylMesh[1] = -hLF;
    hCylMesh[2] = hLF;
//    hCylMesh[3] = hPistMin;

    hCylMesh[3] = hPistMin_intake_Shifted; // UNIMORE MODIFIED


    for(label i = 1; i < 4; i++)
    {
        for(label j = 0; j < 8; j++)
        {
            label curPoint = 8*i + j;
            points[curPoint] = points[j];
            points[curPoint].z() = hCylMesh[i];
        }
    }

    forAll(points, pointi)
    {
        Info << "point " << pointi
            << " x = " << points[pointi].x()
            << " y = " << points[pointi].y()
            << " z = " << points[pointi].z() << endl;
    }

    vectorField arcPoints(4*4);

    arcPoints[0].x() = 0;
    arcPoints[0].y() = -bore/2.0;
    arcPoints[0].z() = -hPistMin;

    arcPoints[1].x() = bore/2.0 ;
    arcPoints[1].y() = 0;
    arcPoints[1].z() = -hPistMin;

    arcPoints[2].x() = 0;
    arcPoints[2].y() = bore/2.0;
    arcPoints[2].z() = -hPistMin;

    arcPoints[3].x() = -bore/2.0;
    arcPoints[3].y() = 0;
    arcPoints[3].z() = -hPistMin;

    for(label i = 1; i < 4; i++)
    {
        for(label j = 0; j < 4; j++)
        {
            label curPoint = 4*i + j;
            arcPoints[curPoint] = arcPoints[j];
            arcPoints[curPoint].z() = hCylMesh[i];
        }
    }


    forAll(points, pointi)
    {

        meshPointsFile << "(" << token::SPACE
            << points[pointi].x() << token::SPACE
            << points[pointi].y() << token::SPACE
            << points[pointi].z() << token::SPACE
            << ")" << endl;

    }

    labelList arc0(4);
    labelList arc1(4);

    arc0[0] = 0;
    arc0[1] = 1;
    arc0[2] = 7;
    arc0[3] = 6;

    arc1[0] = 1;
    arc1[1] = 7;
    arc1[2] = 6;
    arc1[3] = 0;

    for(label i = 0; i < 4; i++)
    {
        for(label j = 0; j < 4; j++)
        {
            label curPoint = 4*i + j;

            arcFile << "arc "
                    << arc0[j] + i*8 << token::SPACE
                    << arc1[j] + i*8  << token::SPACE
                    << "(" << token::SPACE
                    << arcPoints[curPoint].x() << token::SPACE
                    << arcPoints[curPoint].y() << token::SPACE
                    << arcPoints[curPoint].z() << token::SPACE
                    << ")" << endl;
        }
    }

    label nLevels = 3;
    label nBlocks = 5;
    wordList labelZoneNames(nLevels);
    labelZoneNames[0] = "piston1Cells";
    labelZoneNames[1] = "linerCells";
    labelZoneNames[2] = "piston2Cells";

    PtrList<PtrList<labelList>> blockLevels(nLevels);
    forAll(blockLevels, bi)
    {
        blockLevels.set
        (
            bi,
            new PtrList<labelList>(5)
        );
        forAll(blockLevels[bi], nb)
        {
            blockLevels[bi].set
            (
                nb,
                new labelList(8)
            );
        }
    }

    forAll(blockLevels, nl)
    {

        label startPoint = nl*8;

        blockLevels[nl][0][0] = startPoint + 0;
        blockLevels[nl][0][1] = startPoint + 1;
        blockLevels[nl][0][2] = startPoint + 3;
        blockLevels[nl][0][3] = startPoint + 2;
        blockLevels[nl][0][4] = 8 + blockLevels[nl][0][0] ;
        blockLevels[nl][0][5] = 8 + blockLevels[nl][0][1];
        blockLevels[nl][0][6] = 8 + blockLevels[nl][0][2];
        blockLevels[nl][0][7] = 8 + blockLevels[nl][0][3];

        blockLevels[nl][1][0] = startPoint + 3;
        blockLevels[nl][1][1] = startPoint + 1;
        blockLevels[nl][1][2] = startPoint + 7;
        blockLevels[nl][1][3] = startPoint + 5;
        blockLevels[nl][1][4] = 8 + blockLevels[nl][1][0] ;
        blockLevels[nl][1][5] = 8 + blockLevels[nl][1][1];
        blockLevels[nl][1][6] = 8 + blockLevels[nl][1][2];
        blockLevels[nl][1][7] = 8 + blockLevels[nl][1][3];


        blockLevels[nl][2][0] = startPoint + 4;
        blockLevels[nl][2][1] = startPoint + 5;
        blockLevels[nl][2][2] = startPoint + 7;
        blockLevels[nl][2][3] = startPoint + 6;
        blockLevels[nl][2][4] = 8 + blockLevels[nl][2][0] ;
        blockLevels[nl][2][5] = 8 + blockLevels[nl][2][1];
        blockLevels[nl][2][6] = 8 + blockLevels[nl][2][2];
        blockLevels[nl][2][7] = 8 + blockLevels[nl][2][3];

        blockLevels[nl][3][0] = startPoint + 0;
        blockLevels[nl][3][1] = startPoint + 2;
        blockLevels[nl][3][2] = startPoint + 4;
        blockLevels[nl][3][3] = startPoint + 6;
        blockLevels[nl][3][4] = 8  + blockLevels[nl][3][0] ;
        blockLevels[nl][3][5] = 8  + blockLevels[nl][3][1];
        blockLevels[nl][3][6] = 8  + blockLevels[nl][3][2];
        blockLevels[nl][3][7] = 8  + blockLevels[nl][3][3];

        blockLevels[nl][4][0] = startPoint + 2;
        blockLevels[nl][4][1] = startPoint + 3;
        blockLevels[nl][4][2] = startPoint + 5;
        blockLevels[nl][4][3] = startPoint + 4;
        blockLevels[nl][4][4] = 8  + blockLevels[nl][4][0] ;
        blockLevels[nl][4][5] = 8  + blockLevels[nl][4][1];
        blockLevels[nl][4][6] = 8  + blockLevels[nl][4][2];
        blockLevels[nl][4][7] = 8  + blockLevels[nl][4][3];

    }

    // write cyl. blocks

    PtrList<PtrList<labelList>> blockRes(nLevels);
    forAll(blockRes, bi)
    {
        blockRes.set
        (
            bi,
            new PtrList<labelList>(5)
        );
        forAll(blockRes[bi], nb)
        {
            blockRes[bi].set
            (
                nb,
                new labelList(3)
            );
        }
    }

    blockRes[0][0][0] = nXYCyl;
    blockRes[0][0][1] = nSideCyl;
    blockRes[0][0][2] = nZLayer;
    blockRes[0][1][0] = nSideCyl;
    blockRes[0][1][1] = nXYCyl;
    blockRes[0][1][2] = nZLayer;
    blockRes[0][2][0] = nXYCyl;
    blockRes[0][2][1] = nSideCyl;
    blockRes[0][2][2] = nZLayer;
    blockRes[0][3][0] = nSideCyl;
    blockRes[0][3][1] = nXYCyl;
    blockRes[0][3][2] = nZLayer;
    blockRes[0][4][0] = nXYCyl;
    blockRes[0][4][1] = nXYCyl;
    blockRes[0][4][2] = nZLayer;

    blockRes[1][0][0] = nXYCyl;
    blockRes[1][0][1] = nSideCyl;
    blockRes[1][0][2] = nZCyl;
    blockRes[1][1][0] = nSideCyl;
    blockRes[1][1][1] = nXYCyl;
    blockRes[1][1][2] = nZCyl;
    blockRes[1][2][0] = nXYCyl;
    blockRes[1][2][1] = nSideCyl;
    blockRes[1][2][2] = nZCyl;
    blockRes[1][3][0] = nSideCyl;
    blockRes[1][3][1] = nXYCyl;
    blockRes[1][3][2] = nZCyl;
    blockRes[1][4][0] = nXYCyl;
    blockRes[1][4][1] = nXYCyl;
    blockRes[1][4][2] = nZCyl;

    blockRes[2][0][0] = nXYCyl;
    blockRes[2][0][1] = nSideCyl;
    blockRes[2][0][2] = nZLayer;
    blockRes[2][1][0] = nSideCyl;
    blockRes[2][1][1] = nXYCyl;
    blockRes[2][1][2] = nZLayer;
    blockRes[2][2][0] = nXYCyl;
    blockRes[2][2][1] = nSideCyl;
    blockRes[2][2][2] = nZLayer;
    blockRes[2][3][0] = nSideCyl;
    blockRes[2][3][1] = nXYCyl;
    blockRes[2][3][2] = nZLayer;
    blockRes[2][4][0] = nXYCyl;
    blockRes[2][4][1] = nXYCyl;
    blockRes[2][4][2] = nZLayer;

    forAll(blockLevels, nl)
    {
        forAll(blockLevels[nl], bi)
        {

            Info << "nl = " << nl << ", name = " << labelZoneNames[nl] << endl;

            meshBlocksFile << "hex (";
            forAll(blockLevels[nl][bi], idi)
            {
                meshBlocksFile <<  blockLevels[nl][bi][idi]  << token::SPACE;
            }
            meshBlocksFile << ")" << token::SPACE

            << labelZoneNames[nl] << token::SPACE

            << "(" << Foam::name(blockRes[nl][bi][0]) << token::SPACE
            << Foam::name(blockRes[nl][bi][1]) << token::SPACE
            << Foam::name(blockRes[nl][bi][2]) << token::SPACE
            << ") " << token::SPACE
            << "simpleGrading (1 1 1)" << endl;

        }

    }

    // writeBoundaries

    PtrList<labelList> piston1Faces(5);
    forAll(piston1Faces, pf)
    {
        piston1Faces.set
        (
            pf,
            new labelList(4)
        );
    }

    piston1Faces[0][0] = 0;
    piston1Faces[0][1] = 1;
    piston1Faces[0][2] = 3;
    piston1Faces[0][3] = 2;

    piston1Faces[1][0] = 1;
    piston1Faces[1][1] = 3;
    piston1Faces[1][2] = 5;
    piston1Faces[1][3] = 7;

    piston1Faces[2][0] = 4;
    piston1Faces[2][1] = 5;
    piston1Faces[2][2] = 7;
    piston1Faces[2][3] = 6;

    piston1Faces[3][0] = 0;
    piston1Faces[3][1] = 2;
    piston1Faces[3][2] = 4;
    piston1Faces[3][3] = 6;

    piston1Faces[4][0] = 2;
    piston1Faces[4][1] = 3;
    piston1Faces[4][2] = 5;
    piston1Faces[4][3] = 4;

    forAll(piston1Faces, pi)
    {
        piston1FacesFile << "(" << token::SPACE
                    << piston1Faces[pi][0]  << token::SPACE
                    << piston1Faces[pi][1]  << token::SPACE
                    << piston1Faces[pi][2]  << token::SPACE
                    << piston1Faces[pi][3]  << token::SPACE
                    << ")" << endl;
    }

    forAll(piston1Faces, pi)
    {
        piston2FacesFile << "(" << token::SPACE
                    << piston1Faces[pi][0] + 3*8  << token::SPACE
                    << piston1Faces[pi][1] + 3*8 << token::SPACE
                    << piston1Faces[pi][2] + 3*8 << token::SPACE
                    << piston1Faces[pi][3] + 3*8 << token::SPACE
                    << ")" << endl;
    }

    PtrList<labelList> linerBasePoints(4);
    forAll(linerBasePoints, lp)
    {
        linerBasePoints.set
        (
            lp,
                new labelList(2)
        );
    }

    linerBasePoints[0][0] = 0;
    linerBasePoints[0][1] = 1;

    linerBasePoints[1][0] = 1;
    linerBasePoints[1][1] = 7;

    linerBasePoints[2][0] = 7;
    linerBasePoints[2][1] = 6;

    linerBasePoints[3][0] = 6;
    linerBasePoints[3][1] = 0;

    for(label lp = 0; lp < 3; lp++)
    {
        label curLevelIndex = lp*8;
        label nextLevelIndex = (lp+1)*8;

        for(label st = 0; st < 4; st++)
        {
            linerFacesFile << "(" << token::SPACE
                        << linerBasePoints[st][0] + curLevelIndex  << token::SPACE
                        << linerBasePoints[st][1] + curLevelIndex  << token::SPACE
                        << linerBasePoints[st][1] + nextLevelIndex << token::SPACE
                        << linerBasePoints[st][0] + nextLevelIndex << token::SPACE
                        << ")" << endl;
        }
    }

    string cmd = "blockMesh -case " ;
    cmd += args.caseName();
    runCommand(cmd, false);

    if(createPistonLayerZones)
    {
        word topoSetDictPistonLayerName(meshParametersDict.lookup("topoSetDictPistonLayerName"));
        string cmd1 = "topoSet -case " ;
        cmd1 += args.caseName();
        cmd1 += " -dict system/";
        cmd1 += topoSetDictPistonLayerName;
        runCommand(cmd1, false);
        
        string cmd2 = "rm " ;
        cmd2 += args.caseName();
        cmd2 += "/constant/polyMesh/*Zo*";
        runCommand(cmd2, false , false);
        
        string cmd3 = "rm " ;
        cmd3 += args.caseName();
        cmd3 += "/constant/polyMesh/*Mo*";
        runCommand(cmd3, false, false);

        string cmd4 = "makeEngineMesh -case " ;
        cmd4 += args.caseName();
        runCommand(cmd4, false);

    }

    if(!meshPorts)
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
        cmd = "mergeMeshes -overwrite " ;
        cmd += fullGeometryCaseName;
        cmd += " ";
        cmd += args.caseName();
        runCommand(cmd, false);
    }
}
