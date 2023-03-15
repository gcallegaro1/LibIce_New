// * * Create dictionaries to store and write variables at writeTimes * * //

#ifdef _sparkIgnitionModel

    IOdictionary ignitionVariablesDict
    (
        IOobject
        (
            "ignitionVariables",
            runTime.timeName(),          
            "uniform",
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        )
    );

#endif
