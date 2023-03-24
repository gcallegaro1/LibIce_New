const label statorResolution = 10000;
const label pLineResolution = 1000;
scalar thetaInit = 0;
scalar thetaEnd = 0;

if(thetaIntake > 0 && thetaExhaust > 0)
{
    thetaInit = 0;
    thetaEnd = constant::mathematical::pi;
}
else
{
    FatalErrorIn("intake and exhaust pipes should be on positive z side") << abort(FatalError);
}


scalar deltaTheta = (thetaEnd-thetaInit)/statorResolution;

scalarField thetaStator(statorResolution+1);
scalarField gammaStator(statorResolution+1);
scalarField xStator(statorResolution+1);
scalarField zStator(statorResolution+1);

forAll(gammaStator, gammai)
{
    thetaStator[gammai] = thetaInit + gammai*deltaTheta;

    xStator[gammai] = ecc*::cos(3.0*thetaStator[gammai])+(rRotor+clearance)*::cos(thetaStator[gammai]);
    zStator[gammai] =ecc*::sin(3.0*thetaStator[gammai])+(rRotor+clearance)*::sin(thetaStator[gammai]);

    scalar tanGamma = zStator[gammai]/(xStator[gammai]+SMALL);

    gammaStator[gammai] = ::atan(tanGamma);
    if(gammaStator[gammai] < 0.0)
    {
        gammaStator[gammai] = constant::mathematical::pi + gammaStator[gammai];
    }

    Info << "xStator" << token::TAB << xStator[gammai] << token::TAB << "zStator" << token::TAB << zStator[gammai] << endl;
}


scalar xIntake = interpolateXY(thetaIntake, gammaStator, xStator);
scalar zIntake = interpolateXY(thetaIntake, gammaStator, zStator);

Info << "thetaIntake = " << thetaIntake << ", xIntake = " << xIntake << ", zIntake = " << zIntake << endl;

scalar xExhaust = interpolateXY(thetaExhaust, gammaStator, xStator);
scalar zExhaust = interpolateXY(thetaExhaust, gammaStator, zStator);

Info << "thetaExhaust = " << thetaExhaust << ", xExhaust = " << xExhaust << ", zExhaust = " << zExhaust << endl;

scalar thetaInitSpark = constant::mathematical::pi;
scalar thetaEndSpark = 2.0*constant::mathematical::pi;

deltaTheta = (thetaEndSpark-thetaInitSpark)/statorResolution;

scalarField thetaStatorSpark(statorResolution+1);
scalarField gammaStatorSpark(statorResolution+1);
scalarField xStatorSpark(statorResolution+1);
scalarField zStatorSpark(statorResolution+1);

forAll(gammaStatorSpark, gammai)
{
    thetaStatorSpark[gammai] = thetaInitSpark + gammai*deltaTheta;

    xStatorSpark[gammai] = ecc*::cos(3.0*thetaStatorSpark[gammai])+(rRotor+clearance)*::cos(thetaStatorSpark[gammai]);
    zStatorSpark[gammai] = ecc*::sin(3.0*thetaStatorSpark[gammai])+(rRotor+clearance)*::sin(thetaStatorSpark[gammai]);

    scalar tanGamma = zStatorSpark[gammai]/(xStatorSpark[gammai]+SMALL);

    gammaStatorSpark[gammai] = ::atan(tanGamma);
    if(gammaStatorSpark[gammai] > 0.0)
    {
        gammaStatorSpark[gammai] = constant::mathematical::pi + gammaStatorSpark[gammai];
    }
    else
    {
        gammaStatorSpark[gammai] = 2.0*constant::mathematical::pi + gammaStatorSpark[gammai];
    }

    Info << "xStatorSpark" << token::TAB << xStatorSpark[gammai] << token::TAB << "zStatorSpark" << token::TAB << zStatorSpark[gammai]
            << "gammaStatorSpark" << token::TAB << gammaStatorSpark[gammai] << endl;
}


scalarField xSparks(nSparks);
scalarField zSparks(nSparks);

for(label i = 0; i < nSparks; i++)
{
    Info << "thetaSpark = " << thetaSparks[i] << ", min g = " << min(gammaStatorSpark) << ", max g = " << max(gammaStatorSpark) << endl;
    xSparks[i] = interpolateXY(thetaSparks[i], gammaStatorSpark, xStatorSpark);
    zSparks[i] = interpolateXY(thetaSparks[i], gammaStatorSpark, zStatorSpark);
}

