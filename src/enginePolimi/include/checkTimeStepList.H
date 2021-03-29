        if (timeStepList)
        {
            forAll (timeStepValues, i)
            {
                if
                (
                    mag(timeStepValues[i] - runTime.theta())
                  < 0.5*runTime.deltaTheta()                                 \
                )
                {
                    Info<< "Saving timestep " << timeStepValues[i]
                        << " CA-deg." << endl;
                    Info<< "For time step value << timeStepValues[i]"
                        << " we should have saved" << endl;
                    runTime.writeNow();
                    break;
                }
            }
        }

        if
        (
            mag(runTime.value() - runTime.endTime().value())
            < 0.5*runTime.deltaTValue()
        )
        {
            runTime.writeNow();
        }

