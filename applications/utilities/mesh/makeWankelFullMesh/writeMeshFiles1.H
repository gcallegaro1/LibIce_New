fileName path = args.rootPath()+"/"+args.globalCaseName();

Info << "path is: " << path << endl;

OFstream meshPointsFile1(path/"constant"/"wankelPoints1");

meshPointsFile1 << "(" << token::SPACE
    << statorPolyLinesInv1[0][0].x() << token::SPACE
    << statorPolyLinesInv1[0][0].y() << token::SPACE
    << statorPolyLinesInv1[0][0].z() << token::SPACE
    << ")" << endl;

meshPointsFile1 << "(" << token::SPACE
    << rotorPolyLinesInv1[0][0].x() << token::SPACE
    << rotorPolyLinesInv1[0][0].y() << token::SPACE
    << rotorPolyLinesInv1[0][0].z() << token::SPACE
    << ")" << endl;

meshPointsFile1 << "(" << token::SPACE
    << rotorPolyLinesInv1[1][0].x() << token::SPACE
    << rotorPolyLinesInv1[1][0].y() << token::SPACE
    << rotorPolyLinesInv1[1][0].z() << token::SPACE
    << ")" << endl;

meshPointsFile1 << "(" << token::SPACE
    << statorPolyLinesInv1[1][0].x() << token::SPACE
    << statorPolyLinesInv1[1][0].y() << token::SPACE
    << statorPolyLinesInv1[1][0].z() << token::SPACE
    << ")" << endl;


meshPointsFile1 << "(" << token::SPACE
    << statorPolyLinesInv1[0][pLineResolution].x() << token::SPACE
    << statorPolyLinesInv1[0][pLineResolution].y() << token::SPACE
    << statorPolyLinesInv1[0][pLineResolution].z() << token::SPACE
    << ")" << endl;

meshPointsFile1 << "(" << token::SPACE
    << rotorPolyLinesInv1[0][pLineResolution].x() << token::SPACE
    << rotorPolyLinesInv1[0][pLineResolution].y() << token::SPACE
    << rotorPolyLinesInv1[0][pLineResolution].z() << token::SPACE
    << ")" << endl;

meshPointsFile1 << "(" << token::SPACE
    << rotorPolyLinesInv1[1][pLineResolution].x() << token::SPACE
    << rotorPolyLinesInv1[1][pLineResolution].y() << token::SPACE
    << rotorPolyLinesInv1[1][pLineResolution].z() << token::SPACE
    << ")" << endl;

meshPointsFile1 << "(" << token::SPACE
    << statorPolyLinesInv1[1][pLineResolution].x() << token::SPACE
    << statorPolyLinesInv1[1][pLineResolution].y() << token::SPACE
    << statorPolyLinesInv1[1][pLineResolution].z() << token::SPACE
    << ")" << endl;


OFstream wankelBlocksFile1(path/"constant"/"wankelBlocks1");

wankelBlocksFile1
    << "hex (0 1 2 3 4 5 6 7) rotorCells1 (" << token::SPACE
    << Foam::name(Nx) << token::SPACE
    << Foam::name(Ny) << token::SPACE
    << Foam::name(Nz) << token::SPACE
    << " )  simpleGrading (1 1 1)" << endl;


OFstream wankelPLineFile1(path/"constant"/"wankelPolyLines1");

for(label ns = 0; ns < 2; ns++)
{
    wankelPLineFile1 << "polyLine" << token::SPACE << statorPointAddressing1[ns][0] << token::SPACE << statorPointAddressing1[ns][1] << endl;
    wankelPLineFile1 << "(" << endl;

    forAll(statorPolyLines1[ns], pointi)
    {
        wankelPLineFile1 << token::TAB << "("
            << statorPolyLinesInv1[ns][pointi].x() << token::SPACE
            << statorPolyLinesInv1[ns][pointi].y() << token::SPACE
            << statorPolyLinesInv1[ns][pointi].z() << token::SPACE
            << ")" << endl;
    }
    wankelPLineFile1 << ")" << endl;


    wankelPLineFile1 << "polyLine" << token::SPACE << rotorPointAddressing1[ns][0] << token::SPACE << rotorPointAddressing1[ns][1] << endl;
    wankelPLineFile1 << "(" << endl;
    forAll(rotorPolyLines1[ns], pointi)
    {
        wankelPLineFile1 << token::TAB << "("
            << rotorPolyLinesInv1[ns][pointi].x() << token::SPACE
            << rotorPolyLinesInv1[ns][pointi].y() << token::SPACE
            << rotorPolyLinesInv1[ns][pointi].z() << token::SPACE
            << ")" << endl;
    }
    wankelPLineFile1 << ")" << endl;

}
