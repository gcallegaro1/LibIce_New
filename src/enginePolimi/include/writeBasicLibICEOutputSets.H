if(layering)
{
    PtrList<volScalarField> fieldsToAvInSets(scalarFieldsToAverageInSets.size());

    forAll(fieldsToAvInSets, fieldi)
    {      
            
        fieldsToAvInSets.set
        (
            fieldi
            ,
            const_cast<volScalarField&>
            (
                mesh.lookupObject<volScalarField>
                (
                    scalarFieldsToAverageInSets[fieldi]
                )
            )
        );
    }

    PtrList<volScalarField> fieldsToIntegrateInSets(scalarFieldsToIntegrateInSets.size());

    forAll(fieldsToIntegrateInSets, fieldi)
    {      
            
        fieldsToIntegrateInSets.set
        (
            fieldi
            ,
            const_cast<volScalarField&>
            (
                mesh.lookupObject<volScalarField>
                (
                    scalarFieldsToIntegrateInSets[fieldi]
                )
            )
        );
    }
    
    volScalarField& he = thermo.he();
    
    scalarField fAv(fieldsToAvInSets.size(), 0);
    scalarField fInt(fieldsToIntegrateInSets.size(), 0);
        
    scalar zoneMass = 0;
    scalar ZzoneMass = 0;
    scalar zoneEnergy = 0;
    scalarField massY(Y.size(), 0);
    scalar zoneVol = 0;
    
    label pistonPatchID = -1;
    
    if(!opposedPiston)
    {
        pistonPatchID = mesh.boundaryMesh().findPatchID("piston");
    }
    else
    {
        pistonPatchID = mesh.boundaryMesh().findPatchID("piston1");
    }
    
    label linerPatchID = -1;
    linerPatchID = mesh.boundaryMesh().findPatchID(linerNameForChargeMotions);

    scalarField pistonProjectedArea(mesh.boundary()[pistonPatchID].size(), 0);
    vectorField pistonProjectedAreaCoords(mesh.boundary()[pistonPatchID].size(), vector::zero);

    forAll(pistonProjectedArea, facei)
    {
        pistonProjectedArea[facei] = mesh.boundaryMesh()[pistonPatchID].faceAreas()[facei] & vector(0,0,-1);
        pistonProjectedAreaCoords[facei] = mesh.boundaryMesh()[pistonPatchID].faceCentres()[facei] * pistonProjectedArea[facei];
    }

    scalar totPistonProjectedArea = sum(pistonProjectedArea);
    vector totPistonProjectedAreaCoords = sum(pistonProjectedAreaCoords);

    reduce(totPistonProjectedArea, sumOp<scalar>());
    reduce(totPistonProjectedAreaCoords, sumOp<vector>());

    vector pistonCenter = totPistonProjectedAreaCoords/totPistonProjectedArea;
    
    // Loop through cell centres
    forAll(mesh.C(), celli)
    {        
        vector centre = mesh.C()[celli];
        scalar xDist = mag(centre.x() - pistonCenter.x());
        scalar yDist = mag(centre.y() - pistonCenter.y());
        scalar rCalc = Foam::sqrt(sqr(xDist) + sqr(yDist));
                
        if(rCalc <= refRadius)
        {
            zoneMass += rho[celli]*mesh.V()[celli];
            ZzoneMass += rho[celli]*Z[celli]*mesh.V()[celli];
            zoneVol += mesh.V()[celli];
        
            forAll(fieldsToAvInSets, i)
            {
                if(fieldsToAvInSets[i].name() == "p")
                {
                    fAv[i] += fieldsToAvInSets[i][celli]*mesh.V()[celli];
                }
                else if(fieldsToAvInSets[i].name() == "T")
                {
                    zoneEnergy += rho[celli]*he[celli]*mesh.V()[celli];
                    forAll(Y, ns)
                    {
                        massY[ns] += rho[celli]*Y[ns][celli]*mesh.V()[celli];
                    }
                }
                else
                {
                    fAv[i] += rho[celli]*fieldsToAvInSets[i][celli]*mesh.V()[celli];
                }            
            }               

            forAll(fieldsToIntegrateInSets, i)
            {
                fInt[i] += rho[celli]*fieldsToIntegrateInSets[i][celli]*mesh.V()[celli];
            }
        }        
    }
       
    reduce(fAv, sumOp<scalarField>());
    reduce(fInt, sumOp<scalarField>());
    reduce(zoneMass, sumOp<scalar>());
    reduce(ZzoneMass, sumOp<scalar>());
    reduce(zoneVol, sumOp<scalar>());
    reduce(massY, sumOp<scalarField>());
    reduce(zoneEnergy, sumOp<scalar>());

    forAll(fAv, fieldi)
    {
        if(fieldsToAvInSets[fieldi].name() == "p")
        {
            fAv[fieldi] = fAv[fieldi]/zoneVol;
        }
        else if(fieldsToAvInSets[fieldi].name() == "T")
        {

            massY /= zoneMass;

            gasHThermoPhysics mixture = 0.0 * gasProperties[0];

            forAll(massY, i)
            {
                //mixture += massY[i] / gasProperties[i].W() * gasProperties[i];
                mixture += massY[i]  * gasProperties[i];
            }

            scalar tAverage = 0.0;

            scalar pAveraged = 1e5;

            if(he.name() == "e")
            {
                tAverage = mixture.TEs(zoneEnergy/zoneMass, pAveraged, 1000.0);
            }
            else
            {
                #ifdef _haNative
                tAverage = mixture.THa(zoneEnergy/zoneMass, pAveraged, 1000.0);
                #else
                tAverage = mixture.THs(zoneEnergy/zoneMass, pAveraged, 1000.0);
                #endif
            }

            fAv[fieldi] =  tAverage;
        }
        else
        {
            fAv[fieldi] = fAv[fieldi]/zoneMass;
        }
    }
    

    if(Pstream::master())
    {    
        
        forAll(averageScalarFilesInSets, fieldi)
        {      
            if(fieldsToAvInSets[fieldi].name() == "p")
            {
                averageScalarFilesInSets[fieldi] << runTime.timeName();
                averageScalarFilesInSets[fieldi] << tab << fAv[fieldi];
                averageScalarFilesInSets[fieldi] << endl;
            }
            else if(fieldsToAvInSets[fieldi].name() == "T")
            {

                massY /= zoneMass;

                gasHThermoPhysics mixture = 0.0 * gasProperties[0];

                forAll(massY, i)
                {
                    //mixture += massY[i] / gasProperties[i].W() * gasProperties[i];
                    mixture += massY[i]  * gasProperties[i];
                }

                scalar tAverage = 0.0;

                scalar pAveraged = 1e5;

                if(he.name() == "e")
                {
                    tAverage = mixture.TEs(zoneEnergy/zoneMass, pAveraged, 1000.0);
                }
                else
                {
                    #ifdef _haNative
                    tAverage = mixture.THa(zoneEnergy/zoneMass, pAveraged, 1000.0);
                    #else
                    tAverage = mixture.THs(zoneEnergy/zoneMass, pAveraged, 1000.0);
                    #endif
                }

                averageScalarFilesInSets[fieldi] << runTime.timeName();
                averageScalarFilesInSets[fieldi] << tab << fAv[fieldi];
                averageScalarFilesInSets[fieldi] << endl;
            }
            else
            {

                averageScalarFilesInSets[fieldi] << runTime.timeName();
                averageScalarFilesInSets[fieldi] << tab << fAv[fieldi];
                averageScalarFilesInSets[fieldi] << endl;

            }
        }
        
        forAll(integratedScalarFilesInSets, fieldi)
        {
            integratedScalarFilesInSets[fieldi] << runTime.timeName();
            integratedScalarFilesInSets[fieldi] << tab << fInt[fieldi];
            integratedScalarFilesInSets[fieldi] << endl;
        }
        
    }

    if(Pstream::master())
    {    
        massBalZone << runTime.timeName(); 
        massBalZone << tab << zoneMass; 
        massBalZone << endl;

        fuelMassZone << runTime.timeName();
        fuelMassZone << tab << ZzoneMass;
        fuelMassZone << endl;
        
        cylVolZone << runTime.timeName(); 
        cylVolZone << tab << zoneVol;
        cylVolZone << endl;

    }

}
else if(outputZoneIndex > -1) 
{
    PtrList<volScalarField> fieldsToAvInSets(scalarFieldsToAverageInSets.size());

    forAll(fieldsToAvInSets, fieldi)
    {      
            
        fieldsToAvInSets.set
        (
            fieldi
            ,
            const_cast<volScalarField&>
            (
                mesh.lookupObject<volScalarField>
                (
                    scalarFieldsToAverageInSets[fieldi]
                )
            )
        );
    }

    PtrList<volScalarField> fieldsToIntegrateInSets(scalarFieldsToIntegrateInSets.size());

    forAll(fieldsToIntegrateInSets, fieldi)
    {      
            
        fieldsToIntegrateInSets.set
        (
            fieldi
            ,
            const_cast<volScalarField&>
            (
                mesh.lookupObject<volScalarField>
                (
                    scalarFieldsToIntegrateInSets[fieldi]
                )
            )
        );
    }
    
    volScalarField& he = thermo.he();
        
    const cellZone& cz = mesh.cellZones()[outputZoneIndex];    
    
    scalarField fAv(fieldsToAvInSets.size(), 0);
    scalarField fInt(fieldsToIntegrateInSets.size(), 0);
        
    scalar zoneMass = 0;
    scalar ZzoneMass = 0;
    scalar zoneEnergy = 0;
    scalarField massY(Y.size(), 0);
    scalar zoneVol = 0;
    
    forAll(cz, czi)
    {
        label celli = cz[czi];
        
        zoneMass += rho[celli]*mesh.V()[celli];
        ZzoneMass += rho[celli]*Z[celli]*mesh.V()[celli];
        zoneVol += mesh.V()[celli];
        
        forAll(fieldsToAvInSets, i)
        {
            if(fieldsToAvInSets[i].name() == "p")
            {
                fAv[i] += fieldsToAvInSets[i][celli]*mesh.V()[celli];
            }
            else if(fieldsToAvInSets[i].name() == "T")
            {
                zoneEnergy += rho[celli]*he[celli]*mesh.V()[celli];
                forAll(Y, ns)
                {
                    massY[ns] += rho[celli]*Y[ns][celli]*mesh.V()[celli];
                }
            }
            else
            {
                fAv[i] += rho[celli]*fieldsToAvInSets[i][celli]*mesh.V()[celli];
            }            
        }               

        forAll(fieldsToIntegrateInSets, i)
        {
            fInt[i] += rho[celli]*fieldsToIntegrateInSets[i][celli]*mesh.V()[celli];
        }               

    }
        
    reduce(fAv, sumOp<scalarField>());
    reduce(fInt, sumOp<scalarField>());
    reduce(zoneMass, sumOp<scalar>());
    reduce(ZzoneMass, sumOp<scalar>());
    reduce(zoneVol, sumOp<scalar>());
    reduce(massY, sumOp<scalarField>());
    reduce(zoneEnergy, sumOp<scalar>());

    forAll(fAv, fieldi)
    {
        if(fieldsToAvInSets[fieldi].name() == "p")
        {
            fAv[fieldi] = fAv[fieldi]/zoneVol;
        }
        else if(fieldsToAvInSets[fieldi].name() == "T")
        {

            massY /= zoneMass;

            gasHThermoPhysics mixture = 0.0 * gasProperties[0];

            forAll(massY, i)
            {
                //mixture += massY[i] / gasProperties[i].W() * gasProperties[i];
                mixture += massY[i]  * gasProperties[i];
            }

            scalar tAverage = 0.0;

            scalar pAveraged = 1e5;

            if(he.name() == "e")
            {
                tAverage = mixture.TEs(zoneEnergy/zoneMass, pAveraged, 1000.0);
            }
            else
            {
                #ifdef _haNative
                tAverage = mixture.THa(zoneEnergy/zoneMass, pAveraged, 1000.0);
                #else
                tAverage = mixture.THs(zoneEnergy/zoneMass, pAveraged, 1000.0);
                #endif
            }

            fAv[fieldi] =  tAverage;
        }
        else
        {
            fAv[fieldi] = fAv[fieldi]/zoneMass;
        }
    }
    

    if(Pstream::master())
    {    
        
        forAll(averageScalarFilesInSets, fieldi)
        {      
            if(fieldsToAvInSets[fieldi].name() == "p")
            {
                averageScalarFilesInSets[fieldi] << runTime.timeName();
                averageScalarFilesInSets[fieldi] << tab << fAv[fieldi];
                averageScalarFilesInSets[fieldi] << endl;
            }
            else if(fieldsToAvInSets[fieldi].name() == "T")
            {

                massY /= zoneMass;

                gasHThermoPhysics mixture = 0.0 * gasProperties[0];

                forAll(massY, i)
                {
                    //mixture += massY[i] / gasProperties[i].W() * gasProperties[i];
                    mixture += massY[i]  * gasProperties[i];
                }

                scalar tAverage = 0.0;

                scalar pAveraged = 1e5;

                if(he.name() == "e")
                {
                    tAverage = mixture.TEs(zoneEnergy/zoneMass, pAveraged, 1000.0);
                }
                else
                {
                    #ifdef _haNative
                    tAverage = mixture.THa(zoneEnergy/zoneMass, pAveraged, 1000.0);
                    #else
                    tAverage = mixture.THs(zoneEnergy/zoneMass, pAveraged, 1000.0);
                    #endif
                }

                averageScalarFilesInSets[fieldi] << runTime.timeName();
                averageScalarFilesInSets[fieldi] << tab << fAv[fieldi];
                averageScalarFilesInSets[fieldi] << endl;
            }
            else
            {

                averageScalarFilesInSets[fieldi] << runTime.timeName();
                averageScalarFilesInSets[fieldi] << tab << fAv[fieldi];
                averageScalarFilesInSets[fieldi] << endl;

            }
        }
        
        forAll(integratedScalarFilesInSets, fieldi)
        {
            integratedScalarFilesInSets[fieldi] << runTime.timeName();
            integratedScalarFilesInSets[fieldi] << tab << fInt[fieldi];
            integratedScalarFilesInSets[fieldi] << endl;
        }
        
    }

    if(Pstream::master())
    {    
        massBalZone << runTime.timeName(); 
        massBalZone << tab << zoneMass; 
        massBalZone << endl;

        fuelMassZone << runTime.timeName();
        fuelMassZone << tab << ZzoneMass;
        fuelMassZone << endl;
        
        cylVolZone << runTime.timeName(); 
        cylVolZone << tab << zoneVol;
        cylVolZone << endl;

    }

}
