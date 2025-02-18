scalarField thetaRotor1(pLineResolution+1);
scalar tr01 = constant::mathematical::pi/6.0;
scalar tr11 = constant::mathematical::pi/2.0;

//tr01 += apexAngle*constant::mathematical::pi/180.0;
//tr11 -= apexAngle*constant::mathematical::pi/180.0;

tr01 += apexAngle*constant::mathematical::pi/180.0;
tr11 -= apexAngle*constant::mathematical::pi/180.0;


scalar deltaThetaRotor1 = (tr11-tr01)/pLineResolution;

forAll(thetaRotor1, thetai)
{
    thetaRotor1[thetai] = tr01 + thetai*deltaThetaRotor1;  
}


scalarField yRotorPL1(2);
yRotorPL1[0] = y0Stator - 0.5*thickness;
yRotorPL1[1] = y0Stator + 0.5*thickness;

label rotorPointAddressing1[2][2];

rotorPointAddressing1[0][0] = 1;
rotorPointAddressing1[0][1] = 5;
rotorPointAddressing1[1][0] = 2;
rotorPointAddressing1[1][1] = 6;

PtrList<pointField> rotorPolyLines1(2);

forAll(rotorPolyLines1, rpli)
{
    rotorPolyLines1.set
    (
        rpli,
        new pointField(pLineResolution+1)
    );
}

forAll(rotorPolyLines1, spli)
{
    forAll(thetaRotor1, thetai)
    {

        scalar py = yStatorPL1[spli];

        scalar thetaGen1 = thetaRotor1[thetai];

        scalar T1x =  rRotor*::cos(2.0*thetaGen1);
        scalar T2x = 3.0*sqr(ecc)/(2.0*rRotor) * (::cos(8.0*thetaGen1) - ::cos(4.0*thetaGen1));
        scalar T3x = ecc*::sqrt
        (
            1.0 - 9*sqr(ecc/rRotor)*sqr(::sin(3.0*thetaGen1))
        )
        *
        (::cos(5.0*thetaGen1) + ::cos(thetaGen1));

        scalar x0 = T1x + T2x + T3x;

        scalar T1z =  rRotor*::sin(2.0*thetaGen1);
        scalar T2z = 3.0*sqr(ecc)/(2.0*rRotor) * (::sin(8.0*thetaGen1) + ::sin(4.0*thetaGen1));
        scalar T3z = ecc*::sqrt
        (
            1.0 - 9.0*sqr(ecc/rRotor)*sqr(::sin(3.0*thetaGen1))
        )
        *
        (::sin(5.0*thetaGen1) - ::sin(thetaGen1));

        scalar z0 = T1z + T2z + T3z;

        scalar px = -ecc*::cos(curTheta) + x0*::cos(curTheta/3.0) + z0*::sin(curTheta/3.0);
        scalar pz = ecc*::sin(curTheta) - x0*::sin(curTheta/3.0) +  z0*::cos(curTheta/3.0);

        rotorPolyLines1[spli][thetai] = (point(px, py, pz));

    }
}

/*
Info << "rotorPolyLines" << endl;

forAll(rotorPolyLines1, rpli)
{
    Info << "Level " << rpli << endl;
    forAll(rotorPolyLines1[rpli], thetai)
    {
        Info    << thetaRotor1[thetai] << token::TAB
                << rotorPolyLines1[rpli][thetai].x() << token::TAB
                << rotorPolyLines1[rpli][thetai].y() << token::TAB
                << rotorPolyLines1[rpli][thetai].z() << endl;
    }
}
*/


PtrList<pointField>  rotorPolyLinesInv1(2);

forAll(rotorPolyLinesInv1, rpli)
{
    rotorPolyLinesInv1.set
    (
        rpli,
        new pointField(pLineResolution+1)
    );
}

forAll(rotorPolyLinesInv1, rpli)
{
    forAll(rotorPolyLinesInv1[rpli], pointi)
    {
        rotorPolyLinesInv1[rpli][pointi] = rotorPolyLines1[rpli][rotorPolyLines1[rpli].size()-pointi-1];
    }
}
