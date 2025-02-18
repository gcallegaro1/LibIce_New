scalarField thetaStator1(pLineResolution+1);
scalar ts01 = constant::mathematical::pi - curTheta;
scalar ts11 = 3.0*constant::mathematical::pi - curTheta;

ts01 += 6.0*apexAngle*constant::mathematical::pi/180.0;
ts11 -= 6.0*apexAngle*constant::mathematical::pi/180.0;




thetaStator1 *= constant::mathematical::pi/180.0;

scalar deltaThetaStator1 = (ts11-ts01)/pLineResolution;

forAll(thetaStator1, thetai)
{
    thetaStator1[thetai] = ts01 + thetai*deltaThetaStator1;
}


scalarField yStatorPL1(2);
yStatorPL1[0] = y0Stator - 0.5*thickness;
yStatorPL1[1] = y0Stator + 0.5*thickness;

label statorPointAddressing1[2][2];

statorPointAddressing1[0][0] = 0;
statorPointAddressing1[0][1] = 4;
statorPointAddressing1[1][0] = 3;
statorPointAddressing1[1][1] = 7;

PtrList<pointField> statorPolyLines1(2);

forAll(statorPolyLines1, spli)
{
    statorPolyLines1.set
    (
        spli,
        new pointField(pLineResolution+1)
    );
}

forAll(statorPolyLines1, spli)
{
    forAll(thetaStator1, thetai)
    {
        scalar curTheta = thetaStator1[thetai];
        scalar px = ecc*::cos(curTheta) + (clearance+rRotor)*::cos(curTheta/3.0);
        scalar py = yStatorPL1[spli];
        scalar pz = ecc*::sin(curTheta) + (clearance+rRotor)*::sin(curTheta/3.0);

        statorPolyLines1[spli][thetai] = (point(px, py, pz));

    }
}

/*
Info << "statorPolyLines" << endl;

forAll(statorPolyLines1, spli)
{
    Info << "Level " << spli << endl;
    forAll(statorPolyLines1[spli], thetai)
    {
        Info    << thetaStator1[thetai] << token::TAB
                << statorPolyLines1[spli][thetai].x() << token::TAB
                << statorPolyLines1[spli][thetai].y() << token::TAB
                << statorPolyLines1[spli][thetai].z() << endl;
    }
}
*/

PtrList<pointField> statorPolyLinesInv1(2);

forAll(statorPolyLinesInv1, spli)
{
    statorPolyLinesInv1.set
    (
        spli,
        new pointField(pLineResolution+1)
    );
}

forAll(statorPolyLinesInv1, spli)
{
    forAll(statorPolyLinesInv1[spli], pointi)
    {
        statorPolyLinesInv1[spli][pointi] = statorPolyLines1[spli][statorPolyLines1[spli].size()-pointi-1];
    }
}
