if(writeSpeciesData)
{
    
    scalar totVolMass = fvc::domainIntegrate(rho).value();
    scalar totFuelMass = fvc::domainIntegrate(rho*Z).value();    

    scalar totMoles = 0;
    scalar totMolesDry = 0;
    
    forAll(rho, celli)
    {
        forAll(Y, ns)
        {
            totMoles += rho[celli]*Y[ns][celli]/gasProperties[ns].W()*mesh.V()[celli];
            
            if(Y[ns].name() != "H2O")
            {
                totMolesDry += rho[celli]*Y[ns][celli]/gasProperties[ns].W()*mesh.V()[celli];
            }
            
        }
        
    }

    reduce(totMoles, sumOp<scalar>());
    reduce(totMolesDry, sumOp<scalar>());
    
    scalarField speciesMasses(speciesMass.size());
    
    forAll(speciesMasses, si)
    {
        speciesMasses[si] = fvc::domainIntegrate(rho*Y[outputFilesSpeciesIndex[si]]).value();    
    }

    scalarField speciesMols(speciesMoles.size());
    
    forAll(speciesMols, si)
    {
        speciesMols[si] = fvc::domainIntegrate(rho*Y[outputFilesSpeciesIndex[si]]).value()/gasProperties[outputFilesSpeciesIndex[si]].W();    
    }
    
    if(Pstream::master() || !Pstream::parRun())
    {   
        forAll(speciesMass, si)
        {
            speciesMass[si] << runTime.timeName() << "\t" << speciesMasses[si]/totVolMass << "\t" << speciesMasses[si] << "\t" << speciesMasses[si]/(totFuelMass+VSMALL) <<  endl;
        }            

        forAll(speciesMoles, si)
        {
            speciesMoles[si] 
                << runTime.timeName() << "\t" << speciesMols[si]/totMoles << "\t" << speciesMols[si]/totMolesDry  << "\t" 
                << runTime.timeName() << "\t" << speciesMols[si]/totMoles*1e6 << "\t" << speciesMols[si]/totMolesDry*1e6 
                <<  endl;
        }            

    }

}
