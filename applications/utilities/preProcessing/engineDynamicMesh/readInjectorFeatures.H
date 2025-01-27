//-- Read injector type features

//- Do you need to handle a gas injection process?
Switch gasInjection(engineControlDict.lookupOrDefault("gasInjection",false)); 


//- Do you want to automatically compute SOI and EOI?
Switch calcInjectionStartEnd(engineControlDict.lookupOrDefault("calcInjectionStartEnd",false));


//- Are needed different geometrical meshes during the injection phase
//  (e.g.: internal mehses of the injector, movement of the needle/valve, etc.) 
//  or the same mesh of the engine phase will be used and only a patch need to be open?
//   -) "on" = handle meshes during injection phase with specific dictionaries and STLs 
//             called "enginePhaseInjection" (e.g.: compressionInjection).
//   -) "off" = the same meshes generated during the current engine phase will be used.
//              Only injector inlet patch can be opened and meshes at SOI adn EOI will be
//              anyway generated.
Switch injectorMeshes(engineCycles.engineDict().lookupOrDefault("injectorMeshes",false));


//- What is the name of the INJECTOR lift profile on which SOI and EOI need to be calculated?
word injectorLiftProfileName(engineControlDict.lookupOrDefault<word>("injectorLiftProfileName", "injectorLift"));
