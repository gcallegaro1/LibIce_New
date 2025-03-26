//- Create combustion regimes output for each analyzed time

OFstream combutionRegimesPC(path+"/"+"combustionRegimes_"+runTime.timeName()+".PC");        //- Pre-chamber
OFstream combutionRegimesMC(path+"/"+"combustionRegimes_"+runTime.timeName()+".MC");        //- Main-chamber
OFstream combutionRegimesCyl(path+"/"+"combustionRegimes_"+runTime.timeName()+".Cyl");      //- Closed valves domain

combutionRegimesPC  << "cellIndex [-]" 
                    << "\t" << "uprimeOverSuLimit [-]"      // 2 - uprime / SuLimit
                    << "\t" << "ltOverDeltaLTherm [-]"      // 3 - lt / deltaLTherm 
                    << "\t" << "ltOverDeltaL0 [-]"          // 4 - lt / deltaL0
                    << "\t" << "uprime [m/s]"               // 5 - Turbulence intensity
                    << "\t" << "SuLimit [m/s]"              // 6 - Laminar flame speed
                    << "\t" << "lt [mm]"                    // 7 - Integral length scale
                    << "\t" << "deltaLTherm [mm]"           // 8 - Thermal flame thickness
                    << "\t" << "deltaL0 [mm]"               // 9 -  Flame thickness according to Gulder definition
                    << "\t" << "T [K]"                      // 10 -  Temperature
                    << "\t" << "b [-]"                      // 11 -  Regress variable
                    << "\t" << "Eqvr [-]"                   // 12 -  Equivalence ratio
                    << endl;
                    
combutionRegimesMC  << "cellIndex [-]" 
                    << "\t" << "uprimeOverSuLimit [-]"      // 2 - uprime / SuLimit
                    << "\t" << "ltOverDeltaLTherm [-]"      // 3 - lt / deltaLTherm 
                    << "\t" << "ltOverDeltaL0 [-]"          // 4 - lt / deltaL0
                    << "\t" << "uprime [m/s]"               // 5 - Turbulence intensity
                    << "\t" << "SuLimit [m/s]"              // 6 - Laminar flame speed
                    << "\t" << "lt [mm]"                    // 7 - Integral length scale
                    << "\t" << "deltaLTherm [mm]"           // 8 - Thermal flame thickness
                    << "\t" << "deltaL0 [mm]"               // 9 -  Flame thickness according to Gulder definition
                    << "\t" << "T [K]"                      // 10 -  Temperature
                    << "\t" << "b [-]"                      // 11 -  Regress variable
                    << "\t" << "Eqvr [-]"                   // 12 -  Equivalence ratio
                    << endl;
                    
combutionRegimesCyl << "cellIndex [-]" 
                    << "\t" << "uprimeOverSuLimit [-]"      // 2 - uprime / SuLimit
                    << "\t" << "ltOverDeltaLTherm [-]"      // 3 - lt / deltaLTherm 
                    << "\t" << "ltOverDeltaL0 [-]"          // 4 - lt / deltaL0
                    << "\t" << "uprime [m/s]"               // 5 - Turbulence intensity
                    << "\t" << "SuLimit [m/s]"              // 6 - Laminar flame speed
                    << "\t" << "lt [mm]"                    // 7 - Integral length scale
                    << "\t" << "deltaLTherm [mm]"           // 8 - Thermal flame thickness
                    << "\t" << "deltaL0 [mm]"               // 9 -  Flame thickness according to Gulder definition
                    << "\t" << "T [K]"                      // 10 -  Temperature
                    << "\t" << "b [-]"                      // 11 -  Regress variable
                    << "\t" << "Eqvr [-]"                   // 12 -  Equivalence ratio
                    << endl;
