
if(includeSparks)
{

    label topAddressing[2][2];

    topAddressing[0][0] = 4;
    topAddressing[0][1] = 5;
    topAddressing[1][0] = 7;
    topAddressing[1][1] = 6;


    for(label i = 0; i < 2; i++)
    {
        
        
    
        vectorField pLine(pLineResolution+1);
        
        vector deltaPos = (singleBlockPoints[0][topAddressing[i][1] - 4]-singleBlockPoints[0][topAddressing[i][0]-4])/scalar(pLineResolution);
    

        Info << "deltaPos = " << deltaPos << endl;
        Info << "position0 = " << singleBlockPoints[0][topAddressing[i][0]-4] << ", position1 = " 
        << singleBlockPoints[0][topAddressing[i][0]-4] << endl;

        forAll(pLine, pointi)
        {
            pLine[pointi].x() = singleBlockPoints[0][topAddressing[i][0]-4].x() + pointi*deltaPos.x();
            pLine[pointi].y() = singleBlockPoints[0][topAddressing[i][0]-4].y() + pointi*deltaPos.y();
            pLine[pointi].z() = interpolateXY( pLine[pointi].x(), xStatorSpark, zStatorSpark);
        }

        wankelPLineFile << "polyLine" << token::SPACE << topAddressing[i][0] << token::SPACE << topAddressing[i][1] << endl;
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
