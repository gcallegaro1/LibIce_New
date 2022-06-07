//- Apply additional options specified by the user

const bool withSpray  = args.optionFound("withSpray");


#if(withSpray)

    Info<< "\nSimulation with spray\n" << endl;
    
    #define _withSpray

#endif
