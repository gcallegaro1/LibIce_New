fileName path2 = args.rootPath()+"/"+args.globalCaseName();

Info << "path is: " << path << endl;

OFstream meshPointsFile2(path/"constant"/"wankelPoints2");

meshPointsFile2 << "(" << token::SPACE
    << statorPolyLinesInv2[0][0].x() << token::SPACE
    << statorPolyLinesInv2[0][0].y() << token::SPACE
    << statorPolyLinesInv2[0][0].z() << token::SPACE
    << ")" << endl;

meshPointsFile2 << "(" << token::SPACE
    << rotorPolyLinesInv2[0][0].x() << token::SPACE
    << rotorPolyLinesInv2[0][0].y() << token::SPACE
    << rotorPolyLinesInv2[0][0].z() << token::SPACE
    << ")" << endl;

meshPointsFile2<< "(" << token::SPACE
    << rotorPolyLinesInv2[1][0].x() << token::SPACE
    << rotorPolyLinesInv2[1][0].y() << token::SPACE
    << rotorPolyLinesInv2[1][0].z() << token::SPACE
    << ")" << endl;

meshPointsFile2 << "(" << token::SPACE
    << statorPolyLinesInv2[1][0].x() << token::SPACE
    << statorPolyLinesInv2[1][0].y() << token::SPACE
    << statorPolyLinesInv2[1][0].z() << token::SPACE
    << ")" << endl;


meshPointsFile2 << "(" << token::SPACE
    << statorPolyLinesInv2[0][pLineResolution].x() << token::SPACE
    << statorPolyLinesInv2[0][pLineResolution].y() << token::SPACE
    << statorPolyLinesInv2[0][pLineResolution].z() << token::SPACE
    << ")" << endl;

meshPointsFile2 << "(" << token::SPACE
    << rotorPolyLinesInv2[0][pLineResolution].x() << token::SPACE
    << rotorPolyLinesInv2[0][pLineResolution].y() << token::SPACE
    << rotorPolyLinesInv2[0][pLineResolution].z() << token::SPACE
    << ")" << endl;

meshPointsFile2 << "(" << token::SPACE
    << rotorPolyLinesInv2[1][pLineResolution].x() << token::SPACE
    << rotorPolyLinesInv2[1][pLineResolution].y() << token::SPACE
    << rotorPolyLinesInv2[1][pLineResolution].z() << token::SPACE
    << ")" << endl;

meshPointsFile2 << "(" << token::SPACE
    << statorPolyLinesInv2[1][pLineResolution].x() << token::SPACE
    << statorPolyLinesInv2[1][pLineResolution].y() << token::SPACE
    << statorPolyLinesInv2[1][pLineResolution].z() << token::SPACE
    << ")" << endl;


OFstream wankelBlocksFile2(path/"constant"/"wankelBlocks2");

wankelBlocksFile2
    << "hex (8 9 10 11 12 13 14 15) rotorCells2 (" << token::SPACE
    << Foam::name(Nx) << token::SPACE
    << Foam::name(Ny) << token::SPACE
    << Foam::name(Nz) << token::SPACE
    << " )  simpleGrading (1 1 1)" << endl;


OFstream wankelPLineFile2(path/"constant"/"wankelPolyLines2");

for(label ns = 0; ns < 2; ns++)
{
    wankelPLineFile2 << "polyLine" << token::SPACE << statorPointAddressing2[ns][0] << token::SPACE << statorPointAddressing2[ns][1] << endl;
    wankelPLineFile2 << "(" << endl;

    forAll(statorPolyLines2[ns], pointi)
    {
        wankelPLineFile2 << token::TAB << "("
            << statorPolyLinesInv2[ns][pointi].x() << token::SPACE
            << statorPolyLinesInv2[ns][pointi].y() << token::SPACE
            << statorPolyLinesInv2[ns][pointi].z() << token::SPACE
            << ")" << endl;
    }
    wankelPLineFile2 << ")" << endl;


    wankelPLineFile2 << "polyLine" << token::SPACE << rotorPointAddressing2[ns][0] << token::SPACE << rotorPointAddressing2[ns][1] << endl;
    wankelPLineFile2 << "(" << endl;
    
    forAll(rotorPolyLines2[ns], pointi)
    {
        wankelPLineFile2 << token::TAB << "("
            << rotorPolyLinesInv2[ns][pointi].x() << token::SPACE
            << rotorPolyLinesInv2[ns][pointi].y() << token::SPACE
            << rotorPolyLinesInv2[ns][pointi].z() << token::SPACE
            << ")" << endl;
    }
    wankelPLineFile2 << ")" << endl;

}
