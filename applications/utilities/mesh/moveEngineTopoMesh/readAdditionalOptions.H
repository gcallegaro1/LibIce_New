	if(args.options().found("startTime"))
	{
		runTime.setTime
		(
			runTime.userTimeToTime
			(
				readScalar(IStringStream(args.options()["startTime"])())
			),
			0
		);
	}
	if(args.options().found("endTime"))
	{
		runTime.setEndTime
		(
			runTime.userTimeToTime
			(
				readScalar(IStringStream(args.options()["endTime"])())
			)
		);
	}

	if(args.options().found("writeInterval"))
	{
        runTime.setWriteInterval(runTime.userTimeToTime(readScalar(IStringStream(args.options()["writeInterval"])())), 0);
	}
		
	
