//- Read all magnitudes related to combustion to handle a simulation restart

//- cumRoHR
if (ignitionVariablesDict.found("cumRoHR"))
{
    globRoHR = readScalar(ignitionVariablesDict.lookup("cumRoHR"));
    Info << " --> Read cumRoHR = " << globRoHR << endl; 
}

//- curWork
if (ignitionVariablesDict.found("curWork"))
{
    curWork = readScalar(ignitionVariablesDict.lookup("curWork"));
    Info << " --> Read curWork = " << curWork << endl; 
}

//- cumAhrrWork
if (ignitionVariablesDict.found("cumAhrrWork"))
{
    cumAhrrWork = readScalar(ignitionVariablesDict.lookup("cumAhrrWork"));
    Info << " --> Read cumAhrrWork = " << cumAhrrWork << endl; 
}

//- curPFromRif
if (ignitionVariablesDict.found("curPFromRif"))
{
    curPFromRif = readScalar(ignitionVariablesDict.lookup("curPFromRif"));
    Info << " --> Read curPFromRif = " << curPFromRif << endl; 
}
