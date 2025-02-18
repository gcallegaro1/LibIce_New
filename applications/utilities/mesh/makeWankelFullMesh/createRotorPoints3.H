scalarField thetaRotor3(pLineResolution+1);
scalar tr03 = constant::mathematical::pi*3.0/2.0;
scalar tr13 = constant::mathematical::pi*11.0/6.0;

tr03 += apexAngle*constant::mathematical::pi/180.0;
tr13 -= apexAngle*constant::mathematical::pi/180.0;

scalar deltaThetaRotor3 = (tr13-tr03)/pLineResolution;

forAll(thetaRotor3, thetai)
{
    thetaRotor3[thetai] = tr03 + thetai*deltaThetaRotor3;
}


scalarField yRotorPL3(2);
yRotorPL3[0] = y0Stator - 0.5*thickness;
yRotorPL3[1] = y0Stator + 0.5*thickness;

label rotorPointAddressing3[2][2];

rotorPointAddressing3[0][0] = 17; //16
rotorPointAddressing3[0][1] = 21; //20
rotorPointAddressing3[1][0] = 18; //19
rotorPointAddressing3[1][1] = 22; //23

PtrList<pointField> rotorPolyLines3(2);

forAll(rotorPolyLines3, rpli)
{
    rotorPolyLines3.set
    (
        rpli,
        new pointField(pLineResolution+1)
    );
}

forAll(rotorPolyLines3, spli)
{
    forAll(thetaRotor3, thetai)
    {

        scalar py = yStatorPL3[spli];

        scalar thetaGen3 = thetaRotor3[thetai];

        scalar T1x =  rRotor*::cos(2.0*thetaGen3);
        scalar T2x = 3.0*sqr(ecc)/(2.0*rRotor) * (::cos(8.0*thetaGen3) - ::cos(4.0*thetaGen3));
        scalar T3x = ecc*::sqrt
        (
            1.0 - 9*sqr(ecc/rRotor)*sqr(::sin(3.0*thetaGen3))
        )
        *
        (::cos(5.0*thetaGen3) + ::cos(thetaGen3));

        scalar x0 = T1x + T2x + T3x;

        scalar T1z =  rRotor*::sin(2.0*thetaGen3);
        scalar T2z = 3.0*sqr(ecc)/(2.0*rRotor) * (::sin(8.0*thetaGen3) + ::sin(4.0*thetaGen3));
        scalar T3z = ecc*::sqrt
        (
            1.0 - 9.0*sqr(ecc/rRotor)*sqr(::sin(3.0*thetaGen3))
        )
        *
        (::sin(5.0*thetaGen3) - ::sin(thetaGen3));

        scalar z0 = T1z + T2z + T3z;

        scalar px = -ecc*::cos(curTheta) + x0*::cos(curTheta/3.0) + z0*::sin(curTheta/3.0);
        scalar pz = ecc*::sin(curTheta) - x0*::sin(curTheta/3.0) +  z0*::cos(curTheta/3.0);

        rotorPolyLines3[spli][thetai] = (point(px, py, pz));

    }
}

/*
Info << "rotorPolyLines3" << endl;

forAll(rotorPolyLines3, rpli)
{
    Info << "Level " << rpli << endl;
    forAll(rotorPolyLines3[rpli], thetai)
    {
        Info    << thetaRotor3[thetai] << token::TAB
                << thetaRotor3[thetai] << token::TAB
                << rotorPolyLines3[rpli][thetai].x() << token::TAB
                << rotorPolyLines3[rpli][thetai].y() << token::TAB
                << rotorPolyLines3[rpli][thetai].z() << endl;
    }
}
*/


PtrList<pointField>  rotorPolyLinesInv3(2);

forAll(rotorPolyLinesInv3, rpli)
{
    rotorPolyLinesInv3.set
    (
        rpli,
        new pointField(pLineResolution+1)
    );
}

forAll(rotorPolyLinesInv3, rpli)
{
    forAll(rotorPolyLinesInv3[rpli], pointi)
    {
        rotorPolyLinesInv3[rpli][pointi] = rotorPolyLines3[rpli][rotorPolyLines3[rpli].size()-pointi-1];
    }
}
