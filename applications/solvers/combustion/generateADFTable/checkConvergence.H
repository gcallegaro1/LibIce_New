volScalarField normalizedC(flamelets[0]->regionMesh().lookupObject<volScalarField>("normalizedC"));
scalar maxCFlamelet = max(normalizedC).value();

bool nonEq[nFlamelets];
bool frozenFlameletNow;

for (label nf=0 ; nf<nFlamelets ; nf++)
{		
	nonEq[nf]=true;
	reduce(nonEq[nf] , orOp<bool>());	
}

scalar dTZdtInt[nFlamelets];
scalar dTZdtIntOutput[nFlamelets];
scalar dTZdtIntDen=0;
scalar TZIntDen=0;
scalar dTZdtIntFroz=0;

TZIntDen=fvc::domainIntegrate(flamelets[0]().thermo().T()).value();

//Info<<"Int(T(Z,t=t_SOI) = "<<TZIntDen<<endl;

for (label jj=0 ; jj<nFlamelets ; jj++)
{
//	if(activeFlamelets[jj])
    {	
//	    Info << "flamelet " << jj << " is active" << endl;
        {
    	    volScalarField& TZ=flamelets[jj]().thermo().T();
    	    volScalarField dTZdt=fvc::ddt(TZ);
            dTZdtInt[jj]=fvc::domainIntegrate(dTZdt).value()/TZIntDen;
            dTZdtIntOutput[jj] = dTZdtInt[jj];	
        }
    }
}	


frozenFlameletNow=false;
reduce(frozenFlameletNow , andOp<bool>());

bool crit1(mag(dTZdtInt[0])<dTdZThreshold);
bool crit2(nonEq[0]);
bool crit3(frozenFlameletNow);
bool crit4(runTime.value() > timeForConvergenceCheck);
//Info << "crit1 = " << crit1 << ", crit2 = " << crit2 << ", crit3 = " << crit3 << endl;

//if(frozingFlamelet)
{
//    for (label nf=0 ; nf<(nFlamelets-1) ; nf++)

    if(maxCFlamelet > .05)
    {
	    if
	    (
	        crit1
	        &&
            crit4
            &&
	        crit2
	        &&
	        !crit3
	       
//		    mag(dTZdtInt[nf])<dTdZThreshold
//		    &&
//		    nonEq[nf]
//		    &&
//		    !frozenFlameletNow
	    )
	    {
//			    Info<<"Now Flamelets "<< 0 <<" is frozen\n"<<endl;

                runTime.setEndTime(runTime.value());
                convergedRun = true;
                Info << "Simulation converged at " << runTime.value() << " s" << endl;


			    nonEq[0]=false;
			    reduce(nonEq[0] , orOp<bool>());

			    frozenFlameletNow=false;
			    reduce(frozenFlameletNow , orOp<bool>());

			    //frozingFlamelets << runTime.timeName() << "    " << nf << endl;				
	    }	
    }
}

//Info << "dTZdtInt = " << dTZdtInt[0] << endl;
tolOut << runTime.value() << "\t" <<  dTZdtInt[0] << endl;


/*
{
    volScalarField normalizedC(flamelets[0]->regionMesh().lookupObject<volScalarField>("normalizedC"));
    volScalarField COFlamelet(flamelets[0]->regionMesh().lookupObject<volScalarField>("CO"));
    volScalarField CO2Flamelet(flamelets[0]->regionMesh().lookupObject<volScalarField>("CO2"));
    //scalarField vMeshFlamelet(flamelets[0]->regionMesh().V().value());

    scalar maxCFlamelet = max(normalizedC.internalField());
    reduce(maxCFlamelet, maxOp<scalar>());

    forAll(COCO2Ratio, zi)
    {
        COCO2Ratio[zi] = COFlamelet[closestZCells[zi]]/CO2Flamelet[closestZCells[zi]];
        cValsAtZ[zi] = normalizedC[closestZCells[zi]];
    }

    cIntegralOld = cIntegral;

    cIntegral = 0;
    forAll(normalizedC, rifCelli)
    {
        if
        (
            flamelets[0]->regionMesh().C()[rifCelli].x() > fLibrary->ZMinForLibrary()
            &&
            flamelets[0]->regionMesh().C()[rifCelli].x() < fLibrary->ZMaxForLibrary()
        )
        {
            cIntegral += normalizedC[rifCelli]*flamelets[0]->regionMesh().V()[rifCelli];
        }
    }

    //if(maxCFlamelet > .1)
    {

        scalarField magDeltaCOCO2Ratio = mag(COCO2Ratio - COCO2RatioOld);
        scalarField magDeltaC = mag(cValsAtZ-cValsAtZOld);

        scalarField cAtZInterval(COCO2Ratio.size(), 0);

        for(label icc = 1; icc < cAtZInterval.size() - 1; icc++)
        {
            cAtZInterval[icc] = normalizedC[closestZCells[icc]];
        }

        scalar maxcAtZInterval = max(cAtZInterval);

        magDeltaCOCO2Ratio[0] = 0;
        magDeltaC[0] = 0;
        magDeltaCOCO2Ratio[magDeltaCOCO2Ratio.size()-1] = 0;
        magDeltaC[magDeltaC.size()-1] = 0;

        scalar zAtMaxCOCO2Ratio = 0;
        scalar zAtMaxMagDeltaC = 0;
        scalar zAtMaxC = 0;

        scalar maxMagDCOCO2 = max(magDeltaCOCO2Ratio);
        scalar maxMagDeltaC = max(magDeltaC);

        reduce(maxMagDCOCO2, maxOp<scalar>());
        reduce(maxMagDeltaC, maxOp<scalar>());

        label indexAtMaxMagDeltaCOCO2 = -1;
        forAll(magDeltaCOCO2Ratio, di)
        {
            if(magDeltaCOCO2Ratio[di] == maxMagDCOCO2)
            {
                zAtMaxCOCO2Ratio = zInterval[di];
                indexAtMaxMagDeltaCOCO2 = di;
            }
        }

        reduce(indexAtMaxMagDeltaCOCO2, maxOp<scalar>());

        label indexAtMaxMagDeltaC = -1;
        forAll(magDeltaC, di)
        {
            if(magDeltaC[di] == maxMagDeltaC)
            {
                zAtMaxMagDeltaC = zInterval[di];
                indexAtMaxMagDeltaC = di;
            }
        }

        reduce(indexAtMaxMagDeltaC, maxOp<scalar>());

        label indexAtMaxC = -1;
        forAll(cAtZInterval, di)
        {
            if(cAtZInterval[di] == maxcAtZInterval)
            {
                zAtMaxC = zInterval[di];
                indexAtMaxC = di;
            }
        }

        reduce(indexAtMaxC, maxOp<scalar>());

        Info << "Toll CO/CO2 ratio : " << tollConvCOCO2
                << ", at Z = " << zAtMaxCOCO2Ratio <<  ": max magDeltaCOCO2Ratio = " << maxMagDCOCO2 << ", CO = " << COFlamelet[closestZCells[indexAtMaxMagDeltaCOCO2]]
                << ", at Z = " << zAtMaxMagDeltaC << ": max magDeltaC = " << maxMagDeltaC << ", normalized C = " << normalizedC[closestZCells[indexAtMaxMagDeltaC]]
                << ", max C = " << maxcAtZInterval  << " at Z = " << zAtMaxC << endl;

        scalar ratioForConv  = 0;

        if(maxCFlamelet > .01)
        {

            scalarField ratioConv = magDeltaCOCO2Ratio/(COCO2RatioOld+SMALL);
            ratioConv[0] = 0;
            ratioConv[ratioConv.size() - 1] = 0;

            //ratioForConv = max(ratioConv);

            Info << "cIntegral = " << cIntegral << endl;
            Info << "cIntegralOld = " << cIntegralOld << endl;

            scalar convOnC = (cIntegral-cIntegralOld)/cIntegralOld;

//            if(maxMagDCOCO2 < tollConvCOCO2)
            if(mag(convOnC) < tollConvCOCO2)
            {
                convergedRun = true;
            }
        }

        COCO2RatioOld = COCO2Ratio;
        cValsAtZOld = cValsAtZ;

        if(maxMagDCOCO2 < GREAT)
        {
            tolOut << runTime.value() << "\t" <<  maxMagDCOCO2 << "\t" << maxMagDeltaC << "\t" << ratioForConv << "\t" << cIntegral << endl;
        }

    }

    if(convergedRun)
    {
        runTime.setEndTime(runTime.value());
        Info << "Simulation converged at " << runTime.value() << " s" << endl;
    }

}

*/



