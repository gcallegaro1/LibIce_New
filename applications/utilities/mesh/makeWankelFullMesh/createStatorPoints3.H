scalarField thetaStator3(pLineResolution+1);
scalar ts03 = 3.0*constant::mathematical::pi - curTheta;
scalar ts13 = 5.0*constant::mathematical::pi - curTheta;


ts03 += 6.0*apexAngle*constant::mathematical::pi/180.0;
ts13 -= 6.0*apexAngle*constant::mathematical::pi/180.0;

thetaStator3 *= constant::mathematical::pi/180.0;

scalar deltaThetaStator3 = (ts13-ts03)/pLineResolution;

forAll(thetaStator3, thetai)
{
    thetaStator3[thetai] = ts03 + thetai*deltaThetaStator3;
}


scalarField yStatorPL3(2);
yStatorPL3[0] = y0Stator - 0.5*thickness;
yStatorPL3[1] = y0Stator + 0.5*thickness;

label statorPointAddressing3[2][2];

statorPointAddressing3[0][0] = 16; //17
statorPointAddressing3[0][1] = 20; //21
statorPointAddressing3[1][0] = 19; //18
statorPointAddressing3[1][1] = 23; //22

PtrList<pointField> statorPolyLines3(2);

forAll(statorPolyLines3, spli)
{
    statorPolyLines3.set
    (
        spli,
        new pointField(pLineResolution+1)
    );
}

forAll(statorPolyLines3, spli)
{
    forAll(thetaStator3, thetai)
    {
        scalar curTheta = thetaStator3[thetai];
        scalar px = ecc*::cos(curTheta) + (clearance+rRotor)*::cos(curTheta/3.0);
        scalar py = yStatorPL3[spli];
        scalar pz = ecc*::sin(curTheta) + (clearance+rRotor)*::sin(curTheta/3.0);

        statorPolyLines3[spli][thetai] = (point(px, py, pz));

    }
}

/*
Info << "statorPolyLines3" << endl;

forAll(statorPolyLines3, spli)
{
    Info << "Level " << spli << endl;
    forAll(statorPolyLines3[spli], thetai)
    {
        Info    << thetaStator3[thetai] << token::TAB
                << statorPolyLines3[spli][thetai].x() << token::TAB
                << statorPolyLines3[spli][thetai].y() << token::TAB
                << statorPolyLines3[spli][thetai].z() << endl;
    }
}
*/

PtrList<pointField> statorPolyLinesInv3(2);

forAll(statorPolyLinesInv3, spli)
{
    statorPolyLinesInv3.set
    (
        spli,
        new pointField(pLineResolution+1)
    );
}

forAll(statorPolyLinesInv3, spli)
{
    forAll(statorPolyLinesInv3[spli], pointi)
    {
        statorPolyLinesInv3[spli][pointi] = statorPolyLines3[spli][statorPolyLines3[spli].size()-pointi-1];
    }
}
