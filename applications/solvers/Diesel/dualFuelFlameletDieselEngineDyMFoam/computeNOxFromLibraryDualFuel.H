{

	volScalarField TuForNOx("TuForNOx", Tu);

	if(!flamelets.assumeMixingLine())
	{
		forAll(Tu, celli)
		{

			gasHThermoPhysics uMixture = 0.0 * gasProperties[0];

			scalarField Yunb(Y.size());
			forAll(Yunb, kk)
			{
				Yunb[kk] = Ytracers[kk][celli];
			}

			forAll(Yunb, ns)
			{
				uMixture += Yunb[ns]*gasProperties[ns];
			}

			scalar curh = max(uMixture.Ha(p[celli], 300.), h[celli]);

			TuForNOx[celli] = uMixture.THa(curh, p[celli], T[celli]);

		}
	}
	else
	{

		labelList fuelIndexes(flamelets.fuelIndexes());

		PtrList<volScalarField> Yunburned(Y.size());
		PtrList<volScalarField> YunburnedOutput(Youtput.size());

		forAll(Yunburned, ni)
		{
			Yunburned.set
			(
				ni,
				new volScalarField("Yunb"+Y[ni].name(), Y[ni])
			);
		}

		forAll(YunburnedOutput, ni)
		{
			YunburnedOutput.set
			(
				ni,
				new volScalarField("Yunb"+Youtput[ni].name(), Youtput[ni])
			);
		}


		flamelets.updateComposition
		(
			ZFuel1,
			ZFuel2,
			Yunburned,
			YunburnedOutput,
			Z,
			segZ2,
			.0*normalizedC,
			segC2,
			Chi,
			Tu,
			p
		);

		forAll(Tu, celli)
		{

			gasHThermoPhysics uMixture = 0.0 * gasProperties[0];

			scalarField Yunb(Y.size());
			forAll(Yunb, kk)
			{
				Yunb[kk] = Yunburned[kk][celli];
			}

			forAll(Yunb, ns)
			{
				uMixture += Yunb[ns]*gasProperties[ns];
			}

			scalar hAtCurZ = h[celli];

			gasHThermoPhysics fuelMixture = gasProperties[fuelIndexes[0]];
			scalar hFuel = fuelMixture.Ha(p[celli], flamelets.TFuel1MixingLine());
			scalar hMinFuel = fuelMixture.Ha(p[celli], 310.0);

			if(flamelets.includeFuelEvaporation())
			{
				hFuel -= fuelHl;
				hFuel = max(hFuel, hMinFuel);
			}

			scalar hAir = (hAtCurZ - Z[celli] * hFuel)/(1.0 - Z[celli]);

			gasHThermoPhysics airMixture = 0.0 * gasProperties[0];

			scalarField Yair(Y.size());
			forAll(Yunb, kk)
			{
				Yair[kk] = Ytracers[kk][celli];
			}

			forAll(Yunb, ns)
			{
				airMixture += Yair[ns]*gasProperties[ns];
			}

			hAir = max(hAir, airMixture.Ha(p[celli], 300.0));

			TuForNOx[celli] = airMixture.THa(hAir, p[celli], Tu[celli]);

		}

	}

	if(runTime.outputTime())
	{
		TuForNOx.write();
	}

	Info << "Tu for NOx, max = " << max(TuForNOx).value() << ", Tu for NOx, min = " << min(TuForNOx).value() << endl;

	// Calculate NOx Max
	PtrList<volScalarField> maxNOxList(fuelNames.size());
	
	forAll(maxNOxList, kk)
	{
		maxNOxList.set
		(
			kk,
			new volScalarField 
			(
				NOxLib[kk]->NOxMax
				(
					runTime.deltaTValue(),
					Z,
					segZ2,
					normalizedC,
					segC2,
					Chi,
					Tu,
					p,
					ShSource
				)
			)
		);
	}

	PtrList<volScalarField> normalizedNOxList(fuelNames.size());
	
	forAll(normalizedNOxList, kk)
	{
		normalizedNOxList.set
		(
			kk,
			new volScalarField
			(
				"normalizedNOx"+std::to_string(int(kk)),
				NOxList[kk]/(maxNOxList[kk]+SMALL)
			)
		);
	}
	
	PtrList<volScalarField> NOxRRFromCList(fuelNames.size());
	
	forAll(NOxRRFromCList, kk)
	{
		NOxRRFromCList.set
		(
			kk,
			new volScalarField
			(
				NOxLib[kk]->NOxSourceFromC
				(
					runTime.deltaTValue(),
					Z,
					segZ2,
					normalizedCForRR,
					segC2,
					Chi,
					TuForNOx,
					p,
					rho,
					normalizedNOxList[kk],
					Y,
					h,
					ShSource
				)
			)
		);
	}

	PtrList<volScalarField> normalizedNOxMixList(fuelNames.size());
	
	forAll(normalizedNOxMixList, kk)
	{
		normalizedNOxMixList.set
		(
			kk,
			new volScalarField
			(
				"normalizedNOx"+std::to_string(int(kk)),
				NOxMixList[kk]/(maxNOxList[kk]+SMALL)
			)
		);
	}

	PtrList<volScalarField> NOxMixRRFromCList(fuelNames.size());
	
	forAll(NOxMixRRFromCList, kk)
	{
		NOxMixRRFromCList.set
		(
			kk,
			new volScalarField
			(
				NOxLib[kk]->NOxSourceFromC
				(
					runTime.deltaTValue(),
					Z,
					segZ2,
					normalizedCForRR,
					segC2,
					Chi,
					TuForNOx,
					p,
					rho,
					normalizedNOxMixList[kk],
					Y,
					h,
					ShSource
				)
			)
		);
	}
	

	PtrList<volScalarField> NOxRRFromNOxList(fuelNames.size());
	
	forAll(NOxRRFromNOxList, kk)
	{
		NOxRRFromNOxList.set
		(
			kk,
			new volScalarField
			(
				NOxLib[kk]->NOxSourceFromNOx
				(
					runTime.deltaTValue(),
					Z,
					segZ2,
					normalizedNOxList[kk],
					segC2,
					Chi,
					TuForNOx,
					p,
					rho,
					Y,
					h,
					ShSource
				)
			)
		);
	}

	PtrList<volScalarField> RRNOxLibList(fuelNames.size());
	
	forAll(RRNOxLibList, kk)
	{
		RRNOxLibList.set
		(
			kk,
			new volScalarField
			(
				"RRNOxLib"+std::to_string(int(kk)),
				0.0*NOxRRFromCList[kk]
			)
		);
	}
	
	PtrList<volScalarField> ZRatioList(fuelNames.size());
	
	ZRatioList.set
	(
		0,
		new volScalarField
		(
			"ZRatio0",
			ZFuel1/(ZFuel1+ZFuel2+SMALL)
		)
	);
	
	ZRatioList.set
	(
		1,
		new volScalarField
		(
			"ZRatio1",
			1 - ZFuel1/(ZFuel1+ZFuel2+SMALL)
		)
	);
	
	forAll(NOxList, kk)
	{
		forAll(NOxList[kk], celli)
		{
			RRNOxLibList[kk][celli] = 0.0;

			if(normalizedC[celli] > .99)
			{
				RRNOxLibList[kk][celli] = NOxRRFromNOxList[kk][celli];
			}
			else
			{
				RRNOxLibList[kk][celli] = NOxRRFromCList[kk][celli];
			}

			if(normalizedNOxList[kk][celli] > .99)
			{
				RRNOxLibList[kk][celli] = 0.0;
			}

			if(NOxList[kk][celli] > maxNOxList[kk][celli])
			{
				RRNOxLibList[kk][celli] = 0.0;
			}

			if(Z[celli] > flamelets.ZMaxForLibrary())
			{
				RRNOxLibList[kk][celli] = 0.0;
			}

			if(Z[celli] < flamelets.ZMinForLibrary())
			{
				RRNOxLibList[kk][celli] = 0.0;
			}
		}
		
		solve
		(
			fvm::ddt(rho, NOxList[kk])
		+ fvm::div(phi, NOxList[kk])
		- fvm::laplacian(thermo.mu() + rSct * turbulence->mut(), NOxList[kk])
		==
			RRNOxLibList[kk]*ZRatioList[kk]
// 		+ RRNOPollutantLibDestr
		,
			"c"
		);
	}
	
	NOx = NOxList[0] + NOxList[1];

	volScalarField RRNOxMix1("RRNOxLib1", 0.0*RRNOPollutant);
	volScalarField RRNOxMix2("RRNOxLib2", 0.0*RRNOPollutant);

	forAll(normalizedNOxList, kk)
	{
		forAll(normalizedNOxList[kk], celli)
		{
			normalizedNOxList[kk][celli] = min(1.0, NOxList[kk][celli]/(maxNOxList[kk][celli]+SMALL));
		}
		if(runTime.outputTime())
		{
			RRNOxLibList[kk].write();
			normalizedNOxList[kk].write();
			NOxRRFromNOxList[kk].write();
			NOxRRFromCList[kk].write();
		}
	}

	NOx.correctBoundaryConditions();
}


