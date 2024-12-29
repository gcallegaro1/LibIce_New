{

    PtrList<volScalarField> basicFieldsToAverage(scalarFieldsToAverage.size());
    forAll(basicFieldsToAverage, filei)
    {
        if(firstWriteBasicLibICEOutput)
        {
            Info << "Searching for " << scalarFieldsToAverage[filei] << " in basic output for average" << endl;
        }

        volScalarField& f = const_cast<volScalarField&>
        (mesh.lookupObject<volScalarField>(scalarFieldsToAverage[filei]));

        basicFieldsToAverage.set(filei, f);
    }

    PtrList<volScalarField> basicFieldsToIntegrate(scalarFieldsToIntegrate.size());
    forAll(basicFieldsToIntegrate, filei)
    {
        if(firstWriteBasicLibICEOutput)
        {
            Info << "Searching for " << scalarFieldsToIntegrate[filei] << " in basic output for integration" << endl;
        }

        volScalarField& f = const_cast<volScalarField&>
        (mesh.lookupObject<volScalarField>(scalarFieldsToIntegrate[filei]));

        basicFieldsToIntegrate.set(filei, f);
    }

    scalar cylMass = fvc::domainIntegrate(rho).value();

    scalarField avgData(scalarFieldsToAverage.size(), 0.0);
    scalarField integralData(scalarFieldsToIntegrate.size(), 0.0);

    forAll(scalarFieldsToAverage, fieldi)
    {
        //scalar avgData = 0.0;

        const volScalarField& f = basicFieldsToAverage[fieldi];

        if
        (
            (f.name() == "p")
            ||
            (f.name() == "k")
            ||
            (f.name() == "epsilon")
            ||
            (f.name() == "omega")
        )
        {
            avgData[fieldi] = f.weightedAverage(mesh.V()).value();
        }
        else if(f.name() == "T")
        {

            volScalarField& he = thermo.he();

            scalar totEnergy = fvc::domainIntegrate(rho*he).value();
            scalarField massY(Y.size(), 0);
            forAll(massY, i)
            {
                massY[i] = fvc::domainIntegrate(rho*Y[i]).value();
            }
            massY /= cylMass;

            gasHThermoPhysics mixture = 0.0 * gasProperties[0];

            forAll(massY, i)
            {
                mixture += massY[i] * gasProperties[i];
            }

            scalar tAverage = 0.0;

            scalar pAveraged = p.weightedAverage(mesh.V()).value();

            if(he.name() == "e")
            {
                Info << "he.name() = e" << endl;
                tAverage = mixture.TEs(totEnergy/cylMass, pAveraged, 1000.0);
            }
            else
            {
                Info << "he.name() = hs" << endl;
                #ifdef _haNative
                tAverage = mixture.THa(totEnergy/cylMass, pAveraged, 1000.0);
                #else
                tAverage = mixture.THs(totEnergy/cylMass, pAveraged, 1000.0);                
                #endif
            }

            avgData[fieldi] = tAverage;

        }
        else
        {
            scalar rhoInt = fvc::domainIntegrate(rho*f).value();
            avgData[fieldi] = rhoInt/cylMass;
        }
    }

    if(Pstream::master())
    {
        forAll(scalarFieldsToAverage, fieldi)
        {
            //Info << "Field name = " << scalarFieldsToAverage[fieldi] << ", avgData = " <<  avgData[fieldi] << endl;

            scalar curField = avgData[fieldi];
            averageScalarFiles[fieldi] << runTime.timeName();
            averageScalarFiles[fieldi] << tab << avgData[fieldi];
            averageScalarFiles[fieldi] << endl;

        }
    }

    scalar totFuel = fvc::domainIntegrate(rho*Z).value();
    scalar totVol = gSum(mesh.V()) ;

    scalar clearanceDist = 0;
    
    label pistonPatchID = mesh.boundaryMesh().findPatchID("piston");
    label headPatchID = mesh.boundaryMesh().findPatchID("cylinderHead");
    
    if((pistonPatchID > -1) && (headPatchID > -1))
    {
        scalar pistonZMax = max(mesh.boundary()[pistonPatchID].patch().localPoints()).z(); 
        scalar headZMin = min(mesh.boundary()[headPatchID].patch().localPoints()).z(); 
        reduce(pistonZMax, maxOp<scalar>());
        reduce(headZMin, minOp<scalar>());
        clearanceDist = (headZMin - pistonZMax);    
    }
   
    

    if(Pstream::master())
    {
        massBalOut << runTime.timeName();
        massBalOut << tab << cylMass*nSectors;
        massBalOut << endl;

        fuelMassOut << runTime.timeName();
        fuelMassOut << tab << totFuel*nSectors;
        fuelMassOut << endl;

        cylVolOut << runTime.timeName();
        cylVolOut << tab << totVol*nSectors;
        cylVolOut << tab << totVol*nSectors/volAtSimulationStart;
        cylVolOut << tab << 1.0/(totVol*nSectors/volAtSimulationStart);
        cylVolOut << tab << clearanceDist;
        cylVolOut << endl;

        CoNumOut << runTime.timeName();
        CoNumOut << tab << CoNum;
        CoNumOut << endl;

    }

    forAll(scalarFieldsToIntegrate, fieldi)
    {
        integralData[fieldi] = fvc::domainIntegrate(rho*basicFieldsToIntegrate[fieldi]).value();
    }

    if(Pstream::master())
    {
        forAll(scalarFieldsToIntegrate, fieldi)
        {
            integratedScalarFiles[fieldi] << runTime.timeName();
            integratedScalarFiles[fieldi] << tab << integralData[fieldi]*nSectors;
            integratedScalarFiles[fieldi] << endl;
        }
    }

    firstWriteBasicLibICEOutput = false;
}


