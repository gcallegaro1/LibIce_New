scalarField thetaRotor(pLineResolution+1);
scalar tr0 = constant::mathematical::pi/6.0;
scalar tr1 = constant::mathematical::pi/2.0;

tr0 += apexAngle*constant::mathematical::pi/180.0;
tr1 -= apexAngle*constant::mathematical::pi/180.0;

scalar deltaThetaRotor = (tr1-tr0)/pLineResolution;

forAll(thetaRotor, thetai)
{
    thetaRotor[thetai] = tr0 + thetai*deltaThetaRotor;
}


scalarField yRotorPL(2);
yRotorPL[0] = y0Stator - 0.5*thickness;
yRotorPL[1] = y0Stator + 0.5*thickness;

label rotorPointAddressing[2][2];

rotorPointAddressing[0][0] = 1;
rotorPointAddressing[0][1] = 5;
rotorPointAddressing[1][0] = 2;
rotorPointAddressing[1][1] = 6;

PtrList<pointField> rotorPolyLines(2);

forAll(rotorPolyLines, rpli)
{
    rotorPolyLines.set
    (
        rpli,
        new pointField(pLineResolution+1)
    );
}

forAll(rotorPolyLines, spli)
{
    forAll(thetaRotor, thetai)
    {

        scalar py = yStatorPL[spli];

        scalar thetaGen = thetaRotor[thetai];

        scalar T1x =  rRotor*::cos(2.0*thetaGen);
        scalar T2x = 3.0*sqr(ecc)/(2.0*rRotor) * (::cos(8.0*thetaGen) - ::cos(4.0*thetaGen));
        scalar T3x = ecc*::sqrt
        (
            1.0 - 9*sqr(ecc/rRotor)*sqr(::sin(3.0*thetaGen))
        )
        *
        (::cos(5.0*thetaGen) + ::cos(thetaGen));

        scalar x0 = T1x + T2x + T3x;

        scalar T1z =  rRotor*::sin(2.0*thetaGen);
        scalar T2z = 3.0*sqr(ecc)/(2.0*rRotor) * (::sin(8.0*thetaGen) + ::sin(4.0*thetaGen));
        scalar T3z = ecc*::sqrt
        (
            1.0 - 9.0*sqr(ecc/rRotor)*sqr(::sin(3.0*thetaGen))
        )
        *
        (::sin(5.0*thetaGen) - ::sin(thetaGen));

        scalar z0 = T1z + T2z + T3z;

        scalar px = -ecc*::cos(curTheta+thetaOffset) + x0*::cos((curTheta+thetaOffset)/3.0) + z0*::sin((curTheta+thetaOffset)/3.0);
        scalar pz = ecc*::sin(curTheta+thetaOffset) - x0*::sin((curTheta+thetaOffset)/3.0) +  z0*::cos((curTheta+thetaOffset)/3.0);

        rotorPolyLines[spli][thetai] = (point(px, py, pz));

    }
}

//Info << "rotorPolyLines" << endl;

/*
forAll(rotorPolyLines, rpli)
{
    Info << "Level " << rpli << endl;
    forAll(rotorPolyLines[rpli], thetai)
    {
        Info    << thetaRotor[thetai] << token::TAB
                << thetaRotor[thetai] << token::TAB
                << rotorPolyLines[rpli][thetai].x() << token::TAB
                << rotorPolyLines[rpli][thetai].y() << token::TAB
                << rotorPolyLines[rpli][thetai].z() << endl;
    }
}
*/


PtrList<pointField>  rotorPolyLinesInv(2);

forAll(rotorPolyLinesInv, rpli)
{
    rotorPolyLinesInv.set
    (
        rpli,
        new pointField(pLineResolution+1)
    );
}

forAll(rotorPolyLinesInv, rpli)
{
    forAll(rotorPolyLinesInv[rpli], pointi)
    {
        rotorPolyLinesInv[rpli][pointi] = rotorPolyLines[rpli][rotorPolyLines[rpli].size()-pointi-1];
    }
}
