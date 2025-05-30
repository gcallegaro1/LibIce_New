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

scalar xExhaust = interpolateXY(thetaExhaust, gammaStator, xStator);
scalar zExhaust = interpolateXY(thetaExhaust, gammaStator, zStator);

