fileName path = args.rootPath()+"/"+args.globalCaseName();

Info << "path is: " << path << endl;

OFstream meshPointsFile(path/"constant"/"wankelPoints");

meshPointsFile << "(" << token::SPACE
    << statorPolyLinesInv[0][0].x() << token::SPACE
    << statorPolyLinesInv[0][0].y() << token::SPACE
    << statorPolyLinesInv[0][0].z() << token::SPACE
    << ")" << endl;

meshPointsFile << "(" << token::SPACE
    << rotorPolyLinesInv[0][0].x() << token::SPACE
    << rotorPolyLinesInv[0][0].y() << token::SPACE
    << rotorPolyLinesInv[0][0].z() << token::SPACE
    << ")" << endl;

meshPointsFile << "(" << token::SPACE
    << rotorPolyLinesInv[1][0].x() << token::SPACE
    << rotorPolyLinesInv[1][0].y() << token::SPACE
    << rotorPolyLinesInv[1][0].z() << token::SPACE
    << ")" << endl;

meshPointsFile << "(" << token::SPACE
    << statorPolyLinesInv[1][0].x() << token::SPACE
    << statorPolyLinesInv[1][0].y() << token::SPACE
    << statorPolyLinesInv[1][0].z() << token::SPACE
    << ")" << endl;


meshPointsFile << "(" << token::SPACE
    << statorPolyLinesInv[0][pLineResolution].x() << token::SPACE
    << statorPolyLinesInv[0][pLineResolution].y() << token::SPACE
    << statorPolyLinesInv[0][pLineResolution].z() << token::SPACE
    << ")" << endl;

meshPointsFile << "(" << token::SPACE
    << rotorPolyLinesInv[0][pLineResolution].x() << token::SPACE
    << rotorPolyLinesInv[0][pLineResolution].y() << token::SPACE
    << rotorPolyLinesInv[0][pLineResolution].z() << token::SPACE
    << ")" << endl;

meshPointsFile << "(" << token::SPACE
    << rotorPolyLinesInv[1][pLineResolution].x() << token::SPACE
    << rotorPolyLinesInv[1][pLineResolution].y() << token::SPACE
    << rotorPolyLinesInv[1][pLineResolution].z() << token::SPACE
    << ")" << endl;

meshPointsFile << "(" << token::SPACE
    << statorPolyLinesInv[1][pLineResolution].x() << token::SPACE
    << statorPolyLinesInv[1][pLineResolution].y() << token::SPACE
    << statorPolyLinesInv[1][pLineResolution].z() << token::SPACE
    << ")" << endl;


OFstream wankelBlocksFile(path/"constant"/"wankelBlocks");

wankelBlocksFile
    << "hex (0 1 2 3 4 5 6 7) rotorCells (" << token::SPACE
    << Foam::name(Nx) << token::SPACE
    << Foam::name(Ny) << token::SPACE
    << Foam::name(Nz) << token::SPACE
    << " )  simpleGrading (1 1 1)" << endl;


OFstream wankelPLineFile(path/"constant"/"wankelPolyLines");

for(label ns = 0; ns < 2; ns++)
{
    wankelPLineFile << "polyLine" << token::SPACE << statorPointAddressing[ns][0] << token::SPACE << statorPointAddressing[ns][1] << endl;
    wankelPLineFile << "(" << endl;

    forAll(statorPolyLines[ns], pointi)
    {
        wankelPLineFile << token::TAB << "("
            << statorPolyLinesInv[ns][pointi].x() << token::SPACE
            << statorPolyLinesInv[ns][pointi].y() << token::SPACE
            << statorPolyLinesInv[ns][pointi].z() << token::SPACE
            << ")" << endl;
    }
    wankelPLineFile << ")" << endl;


    wankelPLineFile << "polyLine" << token::SPACE << rotorPointAddressing[ns][0] << token::SPACE << rotorPointAddressing[ns][1] << endl;
    wankelPLineFile << "(" << endl;
    forAll(rotorPolyLines[ns], pointi)
    {
        wankelPLineFile << token::TAB << "("
            << rotorPolyLinesInv[ns][pointi].x() << token::SPACE
            << rotorPolyLinesInv[ns][pointi].y() << token::SPACE
            << rotorPolyLinesInv[ns][pointi].z() << token::SPACE
            << ")" << endl;
    }
    wankelPLineFile << ")" << endl;

}
