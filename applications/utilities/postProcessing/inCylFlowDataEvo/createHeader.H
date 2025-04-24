//-- Create header for output files

chargeMotions   << "Theta [cad]" << "\t"                    // 1
                << "T.R. [-]" << "\t"                       // 2
                << "S.R. [-]" << "\t"                       // 3
                << "tke [m2/s2]" << "\t"                    // 4
                << "crossT.R. [-]" << "\t"                  // 5
                << "T.R. mass weighted [-]" << "\t"         // 6
                << "crossT.R. mass weighted [-]" << "\t"    // 7
                << "S.R.  mass weighted [-]"                // 8
                << endl;

chargeMotionsCorr   << "Theta [cad]" << "\t"                    // 1
                    << "T.R. [-]" << "\t"                       // 2
                    << "S.R. [-]" << "\t"                       // 3
                    << "tke [m2/s2]" << "\t"                    // 4
                    << "crossT.R. [-]" << "\t"                  // 5
                    << "T.R. mass weighted [-]" << "\t"         // 6
                    << "crossT.R. mass weighted [-]" << "\t"    // 7
                    << "S.R.  mass weighted [-]"                // 8
                    << endl;

inhomog << "Theta [cad]" << "\t"    // 1 
        << "A/F [-]" << "\t"            // 2
        << "lambda [-]" << "\t"         // 3
        << "ih [-]"                     // 4
        << endl;

avCyl   << "Theta [cad]" << "\t"    // 1
        << "CylPressure [Pa]" << "\t"    // 2
        << "CylTemperature [T]" << "\t" // 3
        << "CylTotMass [kg]" << "\t"     // 4
        << "EngineTotMass [kg]" << "\t"  // 5
        << "CylO2mass [kg]" << "\t"      // 6
        << "CylN2mass [kg]" << "\t"      // 7
        << "CylAirMass [kg]" << "\t"     // 8
        << "CylFuelMass [kg]" << "\t"    // 9
        << "CylAir+EGRMass [kg]" << "\t" // 10
        << "CylEGRMass [kg]"             // 11
        << endl;   

chargeMotionsKinEnCylinder  << "Theta [cad]" << "\t"                    // 1
                            << "Kin. Energy Tumble X [m2/s2]" << "\t"   // 2
                            << "Kin. Energy Tumble Y [m2/s2]" << "\t"   // 3
                            << "Kin. Energy Swirl [m2/s2]" << "\t"      // 4 
                            << "Kin. Energy Tumble X and Y [m2/s2]"     // 5
                            << endl;

kEpsKUuPCyl << "Theta [cad]" << "\t"        // 1
            << "k mean [m2/s2]" << "\t"     // 2
            << "eps mean [m2/s3]" << "\t"   // 3
            << "K mean [m2/s2]" << "\t"     // 4
            << "mag(U) mean [m/s]" << "\t"  // 5
            << "u' mean [m/s]"              // 6
            << endl;

forAll(flowPatches, i)
{
    FlowCyl << "Theta [cad]" << "\t"                    // 1
            << "massFlow [kg/m3]" << "\t"                       // 2
            << "p [Pa]" << "\t"                              // 3
            << "T [K]" << "\t"                              // 4
            << "U [m/s]" << "\t"                              // 5
            << "rho [kg/m3]" << "\t"                            // 6
            << "patchName:" << flowPatches[i] << "\t" ; // 7
}

FlowCyl << endl;

baricenterInerRadii << "Theta [cad]" << "\t"                        // 1
                    << "Center of mass: x [m]" << "\t"              // 2
                    << "Center of mass: y [m]" << "\t"              // 3
                    << "Center of mass: z [m]" << "\t"              // 4
                    << "Inertia radius swirl [m]" << "\t"           // 5
                    << "Inertia radius tumble [m]" << "\t"          // 6
                    << "Inertia radius cross tumble [m]" << "\t"    // 7
                    << endl;

