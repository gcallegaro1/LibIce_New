fileName path3 = args.rootPath()+"/"+args.globalCaseName();

Info << "path is: " << path << endl;

OFstream meshPointsFile3(path/"constant"/"wankelPoints3");

meshPointsFile3 << "(" << token::SPACE
    << statorPolyLinesInv3[0][0].x() << token::SPACE
    << statorPolyLinesInv3[0][0].y() << token::SPACE
    << statorPolyLinesInv3[0][0].z() << token::SPACE
    << ")" << endl;

meshPointsFile3 << "(" << token::SPACE
    << rotorPolyLinesInv3[0][0].x() << token::SPACE
    << rotorPolyLinesInv3[0][0].y() << token::SPACE
    << rotorPolyLinesInv3[0][0].z() << token::SPACE
    << ")" << endl;

meshPointsFile3<< "(" << token::SPACE
    << rotorPolyLinesInv3[1][0].x() << token::SPACE
    << rotorPolyLinesInv3[1][0].y() << token::SPACE
    << rotorPolyLinesInv3[1][0].z() << token::SPACE
    << ")" << endl;

meshPointsFile3 << "(" << token::SPACE
    << statorPolyLinesInv3[1][0].x() << token::SPACE
    << statorPolyLinesInv3[1][0].y() << token::SPACE
    << statorPolyLinesInv3[1][0].z() << token::SPACE
    << ")" << endl;


meshPointsFile3 << "(" << token::SPACE
    << statorPolyLinesInv3[0][pLineResolution].x() << token::SPACE
    << statorPolyLinesInv3[0][pLineResolution].y() << token::SPACE
    << statorPolyLinesInv3[0][pLineResolution].z() << token::SPACE
    << ")" << endl;

meshPointsFile3 << "(" << token::SPACE
    << rotorPolyLinesInv3[0][pLineResolution].x() << token::SPACE
    << rotorPolyLinesInv3[0][pLineResolution].y() << token::SPACE
    << rotorPolyLinesInv3[0][pLineResolution].z() << token::SPACE
    << ")" << endl;

meshPointsFile3 << "(" << token::SPACE
    << rotorPolyLinesInv3[1][pLineResolution].x() << token::SPACE
    << rotorPolyLinesInv3[1][pLineResolution].y() << token::SPACE
    << rotorPolyLinesInv3[1][pLineResolution].z() << token::SPACE
    << ")" << endl;

meshPointsFile3 << "(" << token::SPACE
    << statorPolyLinesInv3[1][pLineResolution].x() << token::SPACE
    << statorPolyLinesInv3[1][pLineResolution].y() << token::SPACE
    << statorPolyLinesInv3[1][pLineResolution].z() << token::SPACE
    << ")" << endl;


OFstream wankelBlocksFile3(path/"constant"/"wankelBlocks3");

wankelBlocksFile3
    << "hex (16 17 18 19 20 21 22 23) rotorCells3 (" << token::SPACE
    << Foam::name(Nx) << token::SPACE
    << Foam::name(Ny) << token::SPACE
    << Foam::name(Nz) << token::SPACE
    << " )  simpleGrading (1 1 1)" << endl;


OFstream wankelPLineFile3(path/"constant"/"wankelPolyLines3");

for(label ns = 0; ns < 2; ns++)
{
    wankelPLineFile3 << "polyLine" << token::SPACE << statorPointAddressing3[ns][0] << token::SPACE << statorPointAddressing3[ns][1] << endl;
    wankelPLineFile3 << "(" << endl;

    forAll(statorPolyLines3[ns], pointi)
    {
        wankelPLineFile3 << token::TAB << "("
            << statorPolyLinesInv3[ns][pointi].x() << token::SPACE
            << statorPolyLinesInv3[ns][pointi].y() << token::SPACE
            << statorPolyLinesInv3[ns][pointi].z() << token::SPACE
            << ")" << endl;
    }
    wankelPLineFile3 << ")" << endl;


    wankelPLineFile3 << "polyLine" << token::SPACE << rotorPointAddressing3[ns][0] << token::SPACE << rotorPointAddressing3[ns][1] << endl;
    wankelPLineFile3 << "(" << endl;
    forAll(rotorPolyLines3[ns], pointi)
    {
        wankelPLineFile3 << token::TAB << "("
            << rotorPolyLinesInv3[ns][pointi].x() << token::SPACE
            << rotorPolyLinesInv3[ns][pointi].y() << token::SPACE
            << rotorPolyLinesInv3[ns][pointi].z() << token::SPACE
            << ")" << endl;
    }
    wankelPLineFile3 << ")" << endl;

}
