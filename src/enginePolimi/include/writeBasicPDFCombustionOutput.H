scalar totPDFFuelMass = fvc::domainIntegrate(rho*scM->Z()).value();

if(procToWrite)
{

    totPDFFuelBomb <<  runTime.timeName() 
                << "\t" << totPDFFuelMass
                << "\t" << totPDFFuelMass/(max(totMassCurr - totMass0, SMALL))
                << endl;

}

