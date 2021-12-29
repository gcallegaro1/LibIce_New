    Switch setSimulationControls(engineSetup.lookup("setSimulationControls"));


    if(setSimulationControls)
    {

        const fileName caseNamePath = caseName;
        


        {

            Time caseRunTime
            (
                Time::controlDictName,
                args.path(),
                caseNamePath
            );

            IOdictionary controlDict
            (
                IOobject
                (
                    "controlDict",
                    caseRunTime.system(),
                    caseRunTime,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE,
                    false
                )
            );
            
            controlDict.remove("writeFormat");
            controlDict.add("writeFormat", "ascii");
            controlDict.regIOobject::write();
            
        }

        Time caseRunTime
        (
            Time::controlDictName,
            args.path(),
            caseNamePath
        );

        IOdictionary controlDict
        (
            IOobject
            (
                "controlDict",
                caseRunTime.system(),
                caseRunTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );

        controlDict.remove("startTime");
        controlDict.add("startTime", IVC);

        dictionary simulationControlDict(engineSetup.subDict("simulationControls"));        
        
        scalar deltaT(readScalar(simulationControlDict.lookup("deltaT")));
        controlDict.remove("deltaT");
        controlDict.add("deltaT", deltaT);
                        
        Switch adjustTimeStep((simulationControlDict.lookup("adjustTimeStep")));
        controlDict.remove("adjustTimeStep");
        controlDict.add("adjustTimeStep", adjustTimeStep);
        
        scalar writeInterval(readScalar(simulationControlDict.lookup("writeInterval")));
        controlDict.remove("writeInterval");
        controlDict.add("writeInterval", writeInterval);
        
        Switch multipleTimeSteps(simulationControlDict.lookup("multipleTimeSteps"));      
          
        if(multipleTimeSteps)
        {
            controlDict.remove("multipleTimeSteps");
            controlDict.add("multipleTimeSteps", multipleTimeSteps);            

            scalarField startTimes(simulationControlDict.lookup("startTimes"));
            controlDict.remove("startTimes");
            controlDict.add("startTimes", startTimes);

            scalarField timeSteps(simulationControlDict.lookup("timeSteps"));
            controlDict.remove("timeSteps");
            controlDict.add("timeSteps", timeSteps);

            scalarField writeIntervals(simulationControlDict.lookup("writeIntervals"));
            controlDict.remove("writeIntervals");
            controlDict.add("writeIntervals", writeIntervals);
        }
        
        scalar endTime(readScalar(simulationControlDict.lookup("endTime")));
        controlDict.remove("endTime");
        controlDict.add("endTime", endTime);

        controlDict.remove("writeFormat");
        controlDict.add("writeFormat", "binary");
        
        controlDict.regIOobject::write();


    }   


