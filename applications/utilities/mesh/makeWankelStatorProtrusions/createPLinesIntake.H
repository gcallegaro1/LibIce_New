

// pLines - intake
{

    // 0-1; 1-7; 7-6; 6-0;

    label bottomAddressing[4][2];

    bottomAddressing[0][0] = 0;
    bottomAddressing[0][1] = 1;

    bottomAddressing[1][0] = 1;
    bottomAddressing[1][1] = 7;

    bottomAddressing[2][0] = 7;
    bottomAddressing[2][1] = 6;

    bottomAddressing[3][0] = 6;
    bottomAddressing[3][1] = 0;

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
            scalar xi = xIntake + dIntake/2.0*::cos(thetai);
            //Info << "xi = " << xi << ", intake = " << xIntake << ", dIntake = " << dIntake/2.0 << ", thetai = " << ::cos(thetai) << endl;
            scalar yi = dIntake/2.0*::sin(thetai);
            //Info << "yi = " << yi << ", dIntake = " << dIntake/2.0 << ", thetai = " << ::sin(thetai) << endl;
            scalar zi = interpolateXY(xi, xStator, zStator);
            //Info << "zi = " << zi  << endl;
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

    bottomAddressing[0][0] = 2;
    bottomAddressing[0][1] = 3;
    bottomAddressing[1][0] = 4;
    bottomAddressing[1][1] = 5;


    for(label i = 0; i < 2; i++)
    {
        vectorField pLine(pLineResolution+1);
        vector deltaPos = (intakeDuctPoints[0][bottomAddressing[i][1]]-intakeDuctPoints[0][bottomAddressing[i][0]])/scalar(pLineResolution);

        Info << "deltaPos = " << deltaPos << endl;

        forAll(pLine, pointi)
        {
            pLine[pointi].x() = intakeDuctPoints[0][bottomAddressing[i][0]].x() + pointi*deltaPos.x();

            //Info << "px = " << intakeDuctPoints[0][bottomAddressing[i][0]].x() << ", delta = " << pointi*deltaPos.x() << endl;

            pLine[pointi].y() = intakeDuctPoints[0][bottomAddressing[i][0]].y() + pointi*deltaPos.y();

            //Info << "py = " << intakeDuctPoints[0][bottomAddressing[i][0]].y() << ", delta = " << pointi*deltaPos.y() << endl;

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


{

    // 1-3; 0-2; 4-6; 5-7

    label bottomAddressing[4][2];

    bottomAddressing[0][0] = 1;
    bottomAddressing[0][1] = 3;
    bottomAddressing[1][0] = 0;
    bottomAddressing[1][1] = 2;
    bottomAddressing[2][0] = 4;
    bottomAddressing[2][1] = 6;
    bottomAddressing[3][0] = 5;
    bottomAddressing[3][1] = 7;


    for(label i = 0; i < 4; i++)
    {
        vectorField pLine(pLineResolution+1);
        vector deltaPos = (intakeDuctPoints[0][bottomAddressing[i][1]]-intakeDuctPoints[0][bottomAddressing[i][0]])/scalar(pLineResolution);

        //Info << "deltaPos = " << deltaPos << endl;

        forAll(pLine, pointi)
        {
            pLine[pointi].x() = intakeDuctPoints[0][bottomAddressing[i][0]].x() + pointi*deltaPos.x();

            //Info << "px = " << intakeDuctPoints[0][bottomAddressing[i][0]].x() << ", delta = " << pointi*deltaPos.x() << endl;

            pLine[pointi].y() = intakeDuctPoints[0][bottomAddressing[i][0]].y() + pointi*deltaPos.y();

            //Info << "py = " << intakeDuctPoints[0][bottomAddressing[i][0]].y() << ", delta = " << pointi*deltaPos.y() << endl;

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

// pLines in the top are:
// - 8-9; 9-15; 15-14; 14-8; done

{

    // 0-1; 1-7; 7-6; 6-0;

    label bottomAddressing[4][2];

    bottomAddressing[0][0] = 8;
    bottomAddressing[0][1] = 9;

    bottomAddressing[1][0] = 9;
    bottomAddressing[1][1] = 15;

    bottomAddressing[2][0] = 15;
    bottomAddressing[2][1] = 14;

    bottomAddressing[3][0] = 14;
    bottomAddressing[3][1] = 8;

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
            scalar xi = xIntake + dIntake/2.0*::cos(thetai);
            //Info << "xi = " << xi << ", intake = " << xIntake << ", dIntake = " << dIntake/2.0 << ", thetai = " << ::cos(thetai) << endl;
            scalar yi = dIntake/2.0*::sin(thetai);
            //Info << "yi = " << yi << ", dIntake = " << dIntake/2.0 << ", thetai = " << ::sin(thetai) << endl;
            scalar zi = zIntake+lIntake;
            //Info << "zi = " << zi  << endl;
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
