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
            scalar specMassFracWork = (max(speciesMasses[si], VSMALL))*3.6e9/((curWork/nSectors)+SMALL);
            speciesMass[si] << runTime.timeName() << "\t" << speciesMasses[si]/totVolMass << "\t" << speciesMasses[si] << "\t" << speciesMasses[si]/(totFuelMass+VSMALL) << "\t" << specMassFracWork <<  endl;
        }            

        forAll(speciesMoles, si)
        {
            speciesMoles[si] 
                << runTime.timeName() << "\t" << speciesMols[si]/totMoles << "\t" << speciesMols[si]/totMolesDry  << "\t" 
                << speciesMols[si]/totMoles*1e6 << "\t" << speciesMols[si]/totMolesDry*1e6 
                <<  endl;
        }            

    }

}

#ifdef _directChemistryIntegration
if(mesh.foundObject<volScalarField>("soot"))
{
    const volScalarField& soot =
    const_cast<volScalarField&>
    (
        mesh.lookupObject<volScalarField>("soot")
    );

    scalar totSootMassCFD = fvc::domainIntegrate(rho*soot).value();
    scalar avSootDensity = totSootMassCFD/gSum(mesh.V());
    scalar totSootMassCFDFracWork = totSootMassCFD*3.6e9/((curWork/nSectors)+SMALL);
    scalar totSootMassCFDFracFuel = totSootMassCFD/(totFuelMass+SMALL);
    
    if(Pstream::master() || !Pstream::parRun())
    {
        sootMassCFD << runTime.timeName() << "\t" << totSootMassCFD * nSectors << endl;

        sootCFDAv << runTime.timeName() << "\t" << avSootDensity
                                        << "\t" <<  totSootMassCFDFracWork
                                        << "\t" <<  totSootMassCFDFracFuel
                                        << endl;
    }
}
#endif
