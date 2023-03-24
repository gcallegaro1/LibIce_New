fileName path = args.rootPath()+"/"+args.globalCaseName();

OFstream meshPointsFile(path/"constant"/"wankelPoints");

meshPointsFile << "("
    << statorPolyLines[0][0].x() << token::SPACE
    << statorPolyLines[0][0].y() << token::SPACE
    << statorPolyLines[0][0].z() << token::SPACE
    << ")" << endl;

meshPointsFile << "("
    << rotorPolyLines[0][0].x() << token::SPACE
    << rotorPolyLines[0][0].y() << token::SPACE
    << rotorPolyLines[0][0].z() << token::SPACE
    << ")" << endl;

meshPointsFile << "("
    << rotorPolyLines[1][0].x() << token::SPACE
    << rotorPolyLines[1][0].y() << token::SPACE
    << rotorPolyLines[1][0].z() << token::SPACE
    << ")" << endl;

meshPointsFile << "("
    << statorPolyLines[1][0].x() << token::SPACE
    << statorPolyLines[1][0].y() << token::SPACE
    << statorPolyLines[1][0].z() << token::SPACE
    << ")" << endl;


meshPointsFile << "("
    << statorPolyLines[0][pLineResolution].x() << token::SPACE
    << statorPolyLines[0][pLineResolution].y() << token::SPACE
    << statorPolyLines[0][pLineResolution].z() << token::SPACE
    << ")" << endl;

meshPointsFile << "("
    << rotorPolyLines[0][pLineResolution].x() << token::SPACE
    << rotorPolyLines[0][pLineResolution].y() << token::SPACE
    << rotorPolyLines[0][pLineResolution].z() << token::SPACE
    << ")" << endl;

meshPointsFile << "("
    << rotorPolyLines[1][pLineResolution].x() << token::SPACE
    << rotorPolyLines[1][pLineResolution].y() << token::SPACE
    << rotorPolyLines[1][pLineResolution].z() << token::SPACE
    << ")" << endl;

meshPointsFile << "("
    << statorPolyLines[1][pLineResolution].x() << token::SPACE
    << statorPolyLines[1][pLineResolution].y() << token::SPACE
    << statorPolyLines[1][pLineResolution].z() << token::SPACE
    << ")" << endl;


OFstream wankelBlocksFile(path/"constant"/"wankelBlocks");

wankelBlocksFile
    << "hex (0 1 2 3 4 5 6 7) (" << token::SPACE
    << Foam::name(Nx) << token::SPACE
    << Foam::name(Ny) << token::SPACE
    << Foam::name(Nz) << token::SPACE
    << " ) simpleGrading (1 1 1)" << endl;


OFstream wankelPLineFile(path/"constant"/"wankelPolyLines");

forAll(label ns = 0; ns < 2; ns++)
{
    wankelPLineFile << "polyLine" << token::SPACE << statorPointAddressing[ns][0] << token::SPACE << statorPointAddressing[ns][1] << endl;
    forAll(statorPolyLines[ns], pointi)
    {
        wankelPLineFile << token::TAB << "("
            << statorPolyLines[ns][pointi].x() << token:SPACE
            << statorPolyLines[ns][pointi].y() << token:SPACE
            << statorPolyLines[ns][pointi].z() << token:SPACE
            << ")"
    }

    wankelPLineFile << "polyLine" << token::SPACE << rotorPointAddressing[ns][0] << token::SPACE << rotorPointAddressing[ns][1] << endl;
    forAll(rotorPolyLines[ns], pointi)
    {
        wankelPLineFile << token::TAB << "("
            << rotorPolyLines[ns][pointi].x() << token:SPACE
            << rotorPolyLines[ns][pointi].y() << token:SPACE
            << rotorPolyLines[ns][pointi].z() << token:SPACE
            << ")"
    }

}
