//- Write the properties of each flame kernel to handle a simulation restart

forAll(monoDimFlameKernels, sparkI)
{
    monoDimFlameKernels[sparkI]().writeKernelProperties();
}

//- Write other common properties
ignitionVariablesDict.add("wrinklingFactor", wrinklingFactor, true);    //- To move into "flameKernelModel" class to handle multiple ignitions

//- Write cumRoHR
ignitionVariablesDict.add("cumRoHR", globRoHR, true);

//- Write curWork
ignitionVariablesDict.add("curWork", curWork, true); 

//- Write cumAhrrWork
ignitionVariablesDict.add("cumAhrrWork", cumAhrrWork, true); 

//- Write curPFromRif
ignitionVariablesDict.add("curPFromRif", curPFromRif, true);


