word simulationType(engineSetup.lookup("simulationType"));

if(simulationType == "sparkIgnition")
{
    #include "setSparkIgnitionSimulation.H"
}

