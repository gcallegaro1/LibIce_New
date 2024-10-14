//- Identifies current engine phase

{
    #include "getEnginePhase.H"

    //- Detect the max/min crank angles of current engine phase
    #include "detectEnginePhaseRanges.H"

    if(gasInjection)
    {
        //- Detect if injection is active
        #include "detectInjectionPhase.H"
                        
        if(injectorMeshes)
        {
            //- Update the max/min crank angles of current engine phase considering injection
            #include "enginePhaseRangesWithInjection.H"
        }
    }
}
