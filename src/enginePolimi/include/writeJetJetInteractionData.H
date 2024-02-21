if(computeJetJetInteraction)
{

    Info << "mainFuelFields = " << mainFuelFields << endl;    
    
    forAll(mainFuelFields, mfi)
    {   
        word mainFuelName = mainFuelFields[mfi];
        word pilotFuelName = pilotFuelFields[mfi];
        
        const volScalarField& mainFuel = const_cast<volScalarField&>
        (
            mesh.lookupObject<volScalarField>
            (
                mainFuelName
            )
        );

        const volScalarField& pilotFuel = const_cast<volScalarField&>
        (
            mesh.lookupObject<volScalarField>
            (
                pilotFuelName
            )
        );

        scalar totPilotFuelMass = fvc::domainIntegrate(rho*pilotFuel).value();
        
        scalar pilotMainInteractingFuel = 0.0;
        
        #ifdef _tabulatedKinetics
        scalar burnedPilotMainInteractingFuel = 0.0;
        #endif
        
        forAll(rho, celli)
        {
            if(mainFuel[celli] > mainJJFuelThreshold)    
            {
                pilotMainInteractingFuel += rho[celli]*pilotFuel[celli]*mesh.V()[celli];    
                #ifdef _tabulatedKinetics
                burnedPilotMainInteractingFuel += rho[celli]*pilotFuel[celli]*mesh.V()[celli]*normalizedC[celli];   
                #endif
            }
        }
                        
        reduce(pilotMainInteractingFuel, sumOp<scalar>());

        #ifdef _tabulatedKinetics
        reduce(burnedPilotMainInteractingFuel, sumOp<scalar>());
        #endif
        
        Info << "pilotMainInteractingFuel = " << pilotMainInteractingFuel << ", totPilotFuelMass = " << totPilotFuelMass << endl;
        
        OFstream& curFile = *JJInterOut[mfi];
        
        if(Pstream::master())
        {
            curFile << runTime.timeName();
            curFile << "\t";
            curFile << pilotMainInteractingFuel/(totPilotFuelMass+SMALL);
            #ifdef _tabulatedKinetics
            curFile << "\t";
            curFile << burnedPilotMainInteractingFuel/(totPilotFuelMass+SMALL);
            #endif
            curFile << endl;
        }
                
        /*
        *JJInterOut[mfi] << runTime.timeName();
        *JJInterOut[mfi] << "\t";
        *JJInterOut[mfi] << pilotMainInteractingFuel/(totPilotFuelMass+SMALL);
        #ifdef _tabulatedKinetics
        *JJInterOut[mfi] << "\t";
        *JJInterOut[mfi] << burnedPilotMainInteractingFuel/(totPilotFuelMass+SMALL);
        #endif
        *JJInterOut[mfi] << "\n";
        */
    }
}
