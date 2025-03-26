scalarField thetaRotor2(pLineResolution+1);
scalar tr02 = constant::mathematical::pi*5.0/6.0;
scalar tr12 = constant::mathematical::pi*7.0/6.0;

//tr02 += apexAngle*constant::mathematical::pi/180.0;
//tr12 -= apexAngle*constant::mathematical::pi/180.0;

tr02 += apexAngle*constant::mathematical::pi/180.0;
tr12 -= apexAngle*constant::mathematical::pi/180.0;


scalar deltaThetaRotor2 = (tr12-tr02)/pLineResolution;

forAll(thetaRotor2, thetai)
{
    thetaRotor2[thetai] = tr02 + thetai*deltaThetaRotor2;
}


scalarField yRotorPL2(2);
yRotorPL2[0] = y0Stator - 0.5*thickness;
yRotorPL2[1] = y0Stator + 0.5*thickness;

label rotorPointAddressing2[2][2];

rotorPointAddressing2[0][0] = 9; //9
rotorPointAddressing2[0][1] = 13; //13
rotorPointAddressing2[1][0] = 10; //10
rotorPointAddressing2[1][1] = 14; //14

PtrList<pointField> rotorPolyLines2(2);

forAll(rotorPolyLines2, rpli)
{
    rotorPolyLines2.set
    (
        rpli,
        new pointField(pLineResolution+1)
    );
}

forAll(rotorPolyLines2, spli)
{
    forAll(thetaRotor2, thetai)
    {

        scalar py = yStatorPL2[spli];

        scalar thetaGen2 = thetaRotor2[thetai];

        scalar T1x =  rRotor*::cos(2.0*thetaGen2);
        scalar T2x = 3.0*sqr(ecc)/(2.0*rRotor) * (::cos(8.0*thetaGen2) - ::cos(4.0*thetaGen2));
        scalar T3x = ecc*::sqrt
        (
            1.0 - 9*sqr(ecc/rRotor)*sqr(::sin(3.0*thetaGen2))
        )
        *
        (::cos(5.0*thetaGen2) + ::cos(thetaGen2));

        scalar x0 = T1x + T2x + T3x;

        scalar T1z =  rRotor*::sin(2.0*thetaGen2);
        scalar T2z = 3.0*sqr(ecc)/(2.0*rRotor) * (::sin(8.0*thetaGen2) + ::sin(4.0*thetaGen2));
        scalar T3z = ecc*::sqrt
        (
            1.0 - 9.0*sqr(ecc/rRotor)*sqr(::sin(3.0*thetaGen2))
        )
        *
        (::sin(5.0*thetaGen2) - ::sin(thetaGen2));

        scalar z0 = T1z + T2z + T3z;

        scalar px = -ecc*::cos(curTheta) + x0*::cos(curTheta/3.0) + z0*::sin(curTheta/3.0);
        scalar pz = ecc*::sin(curTheta) - x0*::sin(curTheta/3.0) +  z0*::cos(curTheta/3.0);

        rotorPolyLines2[spli][thetai] = (point(px, py, pz));

    }
}

/*
Info << "rotorPolyLines" << endl;

forAll(rotorPolyLines2, rpli)
{
    Info << "Level " << rpli << endl;
    forAll(rotorPolyLines2[rpli], thetai)
    {
        Info    << thetaRotor2[thetai] << token::TAB
                << thetaRotor2[thetai] << token::TAB
                << rotorPolyLines2[rpli][thetai].x() << token::TAB
                << rotorPolyLines2[rpli][thetai].y() << token::TAB
                << rotorPolyLines2[rpli][thetai].z() << endl;
    }
}
*/


PtrList<pointField>  rotorPolyLinesInv2(2);

forAll(rotorPolyLinesInv2, rpli)
{
    rotorPolyLinesInv2.set
    (
        rpli,
        new pointField(pLineResolution+1)
    );
}

forAll(rotorPolyLinesInv2, rpli)
{
    forAll(rotorPolyLinesInv2[rpli], pointi)
    {
        rotorPolyLinesInv2[rpli][pointi] = rotorPolyLines2[rpli][rotorPolyLines2[rpli].size()-pointi-1];
    }
}
