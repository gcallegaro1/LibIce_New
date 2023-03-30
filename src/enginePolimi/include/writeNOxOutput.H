
//scalar totCylMolesDry = 0.0;
//scalar totCylMoles = 0.0;

forAll(Y, ns)
{
    totCylMoles += fvc::domainIntegrate(rho*Y[ns]/gasProperties[ns].W()).value();
    if(Y[ns].name() != "H2O")
    {
         totCylMolesDry += fvc::domainIntegrate(rho*Y[ns]/gasProperties[ns].W()).value();
    }
}

scalar ppmNO = fvc::domainIntegrate(rho*YNOPollutant/NOPoll.W()).value()*1e6;
scalar ppmNOLib = fvc::domainIntegrate(rho*NOx/NOPoll.W()).value()*1e6;
scalar ppmNOMix = fvc::domainIntegrate(rho*NOxMix/NOPoll.W()).value()*1e6;


if(Pstream::master() || !Pstream::parRun())
{

    pollNO << runTime.timeName() << "\t" << ppmNO/totCylMolesDry << endl;
    pollNOLib << runTime.timeName() << "\t" << ppmNOLib/totCylMolesDry << endl;
    pollNOWet << runTime.timeName() << "\t" << ppmNO/totCylMoles << endl;
    pollNOWetLib << runTime.timeName() << "\t" << ppmNOLib/totCylMoles << endl;
    pollNOMix << runTime.timeName() << "\t" << ppmNOMix/totCylMolesDry << endl;
    pollNOWetMix << runTime.timeName() << "\t" << ppmNOMix/totCylMoles << endl;
}
