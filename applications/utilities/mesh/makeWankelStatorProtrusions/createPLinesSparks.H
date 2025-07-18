
for(label ns = 0; ns < nSparks; ns++)
{

    npOffset += 16;


    // pLines - exhaust
    {

        // 0-1; 1-7; 7-6; 6-0;

        label bottomAddressing[4][2];

        bottomAddressing[0][0] = 0 + npOffset;
        bottomAddressing[0][1] = 1 + npOffset;

        bottomAddressing[1][0] = 1 + npOffset;
        bottomAddressing[1][1] = 7 + npOffset;

        bottomAddressing[2][0] = 7 + npOffset;
        bottomAddressing[2][1] = 6 + npOffset;

        bottomAddressing[3][0] = 6 + npOffset;
        bottomAddressing[3][1] = 0 + npOffset;

        //bottomAddressing += npOffset;

        for(label i = 0; i < 4; i++)
        {
            scalar thetaAngle = 5.0*constant::mathematical::pi/4.0 + i*constant::mathematical::pi/2.0;
            scalar deltaTheta = constant::mathematical::pi/2.0;
            scalar dTheta = deltaTheta/pLineResolution;

            scalarField thetaInterp(pLineResolution+1);
            forAll(thetaInterp, thetai)
            {
                thetaInterp[thetai] = thetaAngle + thetai*dTheta;
            }

            //Info << thetaInterp*180.0/constant::mathematical::pi;

            vectorField pLine(pLineResolution+1);

            forAll(thetaInterp, ti)
            {
                scalar thetai = thetaInterp[ti];
                scalar xi = xSparks[ns] + dSparks[ns]/2.0*::cos(thetai);
                scalar yi = dSparks[ns]/2.0*::sin(thetai);
                scalar zi = interpolateXY(xi, xStatorSpark, zStatorSpark);
                pLine[ti] = vector(xi,yi,zi);
            }

            //Info << "pLine = " << pLine << endl;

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

    {

        // 2-3 ; 4-5

        label bottomAddressing[2][2];

        bottomAddressing[0][0] = 2 + npOffset;
        bottomAddressing[0][1] = 3 + npOffset;
        bottomAddressing[1][0] = 4 + npOffset;
        bottomAddressing[1][1] = 5 + npOffset;

        //bottomAddressing += npOffset;


        for(label i = 0; i < 2; i++)
        {
            vectorField pLine(pLineResolution+1);
            vector deltaPos = (sparkChamberPoints[ns][0][bottomAddressing[i][1] - npOffset]-sparkChamberPoints[ns][0][bottomAddressing[i][0]- npOffset])/scalar(pLineResolution);

            Info << "deltaPos = " << deltaPos << endl;

            forAll(pLine, pointi)
            {
                pLine[pointi].x() = sparkChamberPoints[ns][0][bottomAddressing[i][0] - npOffset].x() + pointi*deltaPos.x();
                pLine[pointi].y() = sparkChamberPoints[ns][0][bottomAddressing[i][0] - npOffset].y() + pointi*deltaPos.y();
                pLine[pointi].z() = interpolateXY( pLine[pointi].x(), xStatorSpark, zStatorSpark);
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


    {

        // 1-3; 0-2; 4-6; 5-7

        label bottomAddressing[4][2];

        bottomAddressing[0][0] = 1 + npOffset;
        bottomAddressing[0][1] = 3 + npOffset;
        bottomAddressing[1][0] = 0 + npOffset;
        bottomAddressing[1][1] = 2 + npOffset;
        bottomAddressing[2][0] = 4 + npOffset;
        bottomAddressing[2][1] = 6 + npOffset;
        bottomAddressing[3][0] = 5 + npOffset;
        bottomAddressing[3][1] = 7 + npOffset;

        //bottomAddressing += npOffset;

        for(label i = 0; i < 4; i++)
        {
            vectorField pLine(pLineResolution+1);
            vector deltaPos = (sparkChamberPoints[ns][0][bottomAddressing[i][1] - npOffset]-sparkChamberPoints[ns][0][bottomAddressing[i][0] - npOffset])/scalar(pLineResolution);

            Info << "deltaPos = " << deltaPos << endl;

            forAll(pLine, pointi)
            {
                pLine[pointi].x() = sparkChamberPoints[ns][0][bottomAddressing[i][0] - npOffset].x() + pointi*deltaPos.x();
                pLine[pointi].y() = sparkChamberPoints[ns][0][bottomAddressing[i][0] - npOffset].y() + pointi*deltaPos.y();
                pLine[pointi].z() = interpolateXY( pLine[pointi].x(), xStatorSpark, zStatorSpark);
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



    // pLines in the top are:
    // - 8-9; 9-15; 15-14; 14-8; done

    {

        // 0-1; 1-7; 7-6; 6-0;

        label bottomAddressing[4][2];

        bottomAddressing[0][0] = 8 + npOffset;
        bottomAddressing[0][1] = 9 + npOffset;

        bottomAddressing[1][0] = 9 + npOffset;
        bottomAddressing[1][1] = 15 + npOffset;

        bottomAddressing[2][0] = 15 + npOffset;
        bottomAddressing[2][1] = 14 + npOffset;

        bottomAddressing[3][0] = 14 + npOffset;
        bottomAddressing[3][1] = 8 + npOffset;
        //bottomAddressing += npOffset;

        for(label i = 0; i < 4; i++)
        {
            scalar thetaAngle = 5.0*constant::mathematical::pi/4.0 + i*constant::mathematical::pi/2.0;
            scalar deltaTheta = constant::mathematical::pi/2.0;
            scalar dTheta = deltaTheta/pLineResolution;

            scalarField thetaInterp(pLineResolution+1);
            forAll(thetaInterp, thetai)
            {
                thetaInterp[thetai] = thetaAngle + thetai*dTheta;
            }

            //Info << thetaInterp*180.0/constant::mathematical::pi;

            vectorField pLine(pLineResolution+1);

            forAll(thetaInterp, ti)
            {
                scalar thetai = thetaInterp[ti];
                scalar xi = xSparks[ns] + dSparks[ns]/2.0*::cos(thetai);
                scalar yi = dSparks[ns]/2.0*::sin(thetai);
                scalar zi = zSparks[ns]-hSparks[ns];
                pLine[ti] = vector(xi,yi,zi);
            }

            //Info << "pLine = " << pLine << endl;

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
    /*

    */
}

