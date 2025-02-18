scalarField thetaStator2(pLineResolution+1);
scalar ts02 = 5.0*constant::mathematical::pi - curTheta;
scalar ts12 = 7.0*constant::mathematical::pi - curTheta;

ts02 += 6.0*apexAngle*constant::mathematical::pi/180.0;
ts12 -= 6.0*apexAngle*constant::mathematical::pi/180.0;

thetaStator2 *= constant::mathematical::pi/180.0;

scalar deltaThetaStator2 = (ts12-ts02)/pLineResolution;

forAll(thetaStator2, thetai)
{
    thetaStator2[thetai] = ts02 + thetai*deltaThetaStator2;
}


scalarField yStatorPL2(2);
yStatorPL2[0] = y0Stator - 0.5*thickness;
yStatorPL2[1] = y0Stator + 0.5*thickness;

label statorPointAddressing2[2][2];

statorPointAddressing2[0][0] = 8;  //8
statorPointAddressing2[0][1] = 12; //12
statorPointAddressing2[1][0] = 11; //11
statorPointAddressing2[1][1] = 15; //15

PtrList<pointField> statorPolyLines2(2);

forAll(statorPolyLines2, spli)
{
    statorPolyLines2.set
    (
        spli,
        new pointField(pLineResolution+1)
    );
}

forAll(statorPolyLines2, spli)
{
    forAll(thetaStator2, thetai)
    {
        scalar curTheta = thetaStator2[thetai];
        scalar px = ecc*::cos(curTheta) + (clearance+rRotor)*::cos(curTheta/3.0);
        scalar py = yStatorPL2[spli];
        scalar pz = ecc*::sin(curTheta) + (clearance+rRotor)*::sin(curTheta/3.0);

        statorPolyLines2[spli][thetai] = (point(px, py, pz));

    }
}

/*
Info << "statorPolyLines" << endl;

forAll(statorPolyLines2, spli)
{
    Info << "Level " << spli << endl;
    forAll(statorPolyLines2[spli], thetai)
    {
        Info    << thetaStator2[thetai] << token::TAB
                << statorPolyLines2[spli][thetai].x() << token::TAB
                << statorPolyLines2[spli][thetai].y() << token::TAB
                << statorPolyLines2[spli][thetai].z() << endl;
    }
}
*/

PtrList<pointField> statorPolyLinesInv2(2);

forAll(statorPolyLinesInv2, spli)
{
    statorPolyLinesInv2.set
    (
        spli,
        new pointField(pLineResolution+1)
    );
}

forAll(statorPolyLinesInv2, spli)
{
    forAll(statorPolyLinesInv2[spli], pointi)
    {
        statorPolyLinesInv2[spli][pointi] = statorPolyLines2[spli][statorPolyLines2[spli].size()-pointi-1];
    }
}
