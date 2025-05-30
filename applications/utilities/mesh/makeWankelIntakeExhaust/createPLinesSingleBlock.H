

// pLines - single block

{

    // 2-3 ; 4-5

    label bottomAddressing[2][2];

    bottomAddressing[0][0] = 1;
    bottomAddressing[0][1] = 2;
    bottomAddressing[1][0] = 6;
    bottomAddressing[1][1] = 5;


    for(label i = 0; i < 2; i++)
    {
        vectorField pLine(pLineResolution+1);
        vector deltaPos = (singleBlockPoints[0][bottomAddressing[i][1]]-singleBlockPoints[0][bottomAddressing[i][0]])/scalar(pLineResolution);

        Info << "deltaPos = " << deltaPos << endl;

        forAll(pLine, pointi)
        {
            pLine[pointi].x() = singleBlockPoints[0][bottomAddressing[i][0]].x() + pointi*deltaPos.x();

            pLine[pointi].y() = singleBlockPoints[0][bottomAddressing[i][0]].y() + pointi*deltaPos.y();

            pLine[pointi].z() = interpolateXY( pLine[pointi].x(), xStator, zStator);
        }

        wankelPLineFile << "polyLine" << token::SPACE << bottomAddressing[i][0] << token::SPACE << bottomAddressing[i][1] << endl;
        wankelPLineFile << "(" << endl;

        forAll(pLine, pointi)
        {
            wankelPLineFile << token::TAB << "("
                << pLine[pointi].x() << token::SPACE
                << pLine[pointi].y() << token::SPACE
                << pLine[pointi].z() << token::SPACE
                << ")" << endl;
        }
        wankelPLineFile << ")" << endl;

    }


}
