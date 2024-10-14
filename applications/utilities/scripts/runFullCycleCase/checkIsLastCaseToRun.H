// ****** CHECK if this is the last case to run

if(iCycle == engineCycles.nCycleEndTime())
{
    scalar tol = 0.001;
    
    if
    (
        caseEndTime < (engineCycles.endTime()+tol)
        &&
        caseEndTime > (engineCycles.endTime()-tol)
    )
    {   
        isLastCase = true;
        
        Info<< nl << "--> Mesh '" << caseName << "' is a 'lastCase', hence no mapping will be done at the end of the simulation!" << endl;
    }
}
