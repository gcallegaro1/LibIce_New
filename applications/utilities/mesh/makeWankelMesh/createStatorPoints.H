scalarField thetaStator(pLineResolution+1);
scalar ts0 = constant::mathematical::pi - curTheta - thetaOffset;
scalar ts1 = 3.0*constant::mathematical::pi - curTheta - thetaOffset;

ts0 += 6.0*apexAngle*constant::mathematical::pi/180.0;
ts1 -= 6.0*apexAngle*constant::mathematical::pi/180.0;


thetaStator *= constant::mathematical::pi/180.0;

scalar deltaThetaStator = (ts1-ts0)/pLineResolution;

forAll(thetaStator, thetai)
{
    thetaStator[thetai] = ts0 + thetai*deltaThetaStator;
}


scalarField yStatorPL(2);
yStatorPL[0] = y0Stator - 0.5*thickness;
yStatorPL[1] = y0Stator + 0.5*thickness;

label statorPointAddressing[2][2];

statorPointAddressing[0][0] = 0;
statorPointAddressing[0][1] = 4;
statorPointAddressing[1][0] = 3;
statorPointAddressing[1][1] = 7;

PtrList<pointField> statorPolyLines(2);

forAll(statorPolyLines, spli)
{
    statorPolyLines.set
    (
        spli,
        new pointField(pLineResolution+1)
    );
}

forAll(statorPolyLines, spli)
{
    forAll(thetaStator, thetai)
    {
        scalar curThetaStator = thetaStator[thetai];
        scalar px = ecc*::cos(curThetaStator) + (clearance+rRotor)*::cos(curThetaStator/3.0);
        scalar py = yStatorPL[spli];
        scalar pz = ecc*::sin(curThetaStator) + (clearance+rRotor)*::sin(curThetaStator/3.0);

        statorPolyLines[spli][thetai] = (point(px, py, pz));

    }
}

/*
Info << "statorPolyLines" << endl;

forAll(statorPolyLines, spli)
{
    Info << "Level " << spli << endl;
    forAll(statorPolyLines[spli], thetai)
    {
        Info    << thetaStator[thetai] << token::TAB
                << statorPolyLines[spli][thetai].x() << token::TAB
                << statorPolyLines[spli][thetai].y() << token::TAB
                << statorPolyLines[spli][thetai].z() << endl;
    }
}
*/

PtrList<pointField> statorPolyLinesInv(2);

forAll(statorPolyLinesInv, spli)
{
    statorPolyLinesInv.set
    (
        spli,
        new pointField(pLineResolution+1)
    );
}

forAll(statorPolyLinesInv, spli)
{
    forAll(statorPolyLinesInv[spli], pointi)
    {
        statorPolyLinesInv[spli][pointi] = statorPolyLines[spli][statorPolyLines[spli].size()-pointi-1];
    }
}
