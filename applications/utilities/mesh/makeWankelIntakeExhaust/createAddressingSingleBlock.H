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

scalar xInitSpark = 0;
scalar zInitSpark = 0;
scalar xEndSpark = 0;
scalar zEndSpark = 0;

scalarField thetaStatorSpark(0);
scalarField gammaStatorSpark(0);
scalarField xStatorSpark(0);
scalarField zStatorSpark(0);


if(includeSparks)
{

    scalar thetaStartSpark = constant::mathematical::pi;
    scalar thetaFinishSpark = 2.0*constant::mathematical::pi;

    deltaTheta = (thetaFinishSpark-thetaStartSpark)/statorResolution;

    thetaStatorSpark.setSize(statorResolution+1);
    gammaStatorSpark.setSize(statorResolution+1);
    xStatorSpark.setSize(statorResolution+1);
    zStatorSpark.setSize(statorResolution+1);

    forAll(gammaStatorSpark, gammai)
    {
        thetaStatorSpark[gammai] = thetaStartSpark + gammai*deltaTheta;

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

    Info << "ThetaInitSpark = " << thetaInitSpark << ", min gamma = " << min(gammaStatorSpark) << endl;
    Info << "ThetaEndSpark = " << thetaEndSpark << ", min gamma = " << max(gammaStatorSpark) << endl;

    xInitSpark = interpolateXY(thetaInitSpark, gammaStatorSpark, xStatorSpark);
    zInitSpark = interpolateXY(thetaInitSpark, gammaStatorSpark, zStatorSpark);

    xEndSpark = interpolateXY(thetaEndSpark, gammaStatorSpark, xStatorSpark);
    zEndSpark = interpolateXY(thetaEndSpark, gammaStatorSpark, zStatorSpark);

    Info << "xInitSpark = " << xInitSpark << ", zInitSpark = " << zInitSpark << endl;
    Info << "xEndSpark = " << xEndSpark << ", zEndSpark = " << zEndSpark << endl;

}



