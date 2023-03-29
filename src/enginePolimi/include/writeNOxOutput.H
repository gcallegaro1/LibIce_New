
scalar ppmNO = fvc::domainIntegrate(rho*YNOPollutant/NOPoll.W()).value()*1e6;
scalar ppmNOLib = fvc::domainIntegrate(rho*NOx/NOPoll.W()).value()*1e6;
scalar ppmNOMix = fvc::domainIntegrate(rho*NOxMix/NOPoll.W()).value()*1e6;


pollNO << runTime.value() << "\t" << ppmNO/totCylMolesDry << endl;
pollNOLib << runTime.value() << "\t" << ppmNOLib/totCylMolesDry << endl;
pollNOWet << runTime.value() << "\t" << ppmNO/totCylMoles << endl;
pollNOWetLib << runTime.value() << "\t" << ppmNOLib/totCylMoles << endl;
pollNOMix << runTime.value() << "\t" << ppmNOMix/totCylMolesDry << endl;
pollNOWetMix << runTime.value() << "\t" << ppmNOMix/totCylMoles << endl;

