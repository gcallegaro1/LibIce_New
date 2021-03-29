	if(args.options().found("deltaTheta"))
	{
		runTime.setDeltaT
		(
			dimensionedScalar
			(
				"dt",
				dimTime,			
				runTime.userTimeToTime
				(
					readScalar
					(
						IStringStream(args.options()["deltaTheta"])()
					)
				)
			)	
		);	
	}

	if(args.options().found("writeInterval"))
	{
		runTime.setWriteInterval
		(
			runTime.userTimeToTime
			(
				readScalar(IStringStream(args.options()["writeInterval"])())	
			)
		);	
	}


