//- Create average outputs

//-- Pre-chamber    
OFstream globalMixAvValsPC(path+"/"+"globalMixAvVals.PC");
OFstream unnburnedMixAvValsPC(path+"/"+"unburnedMixAvVals.PC");
OFstream burnedMixAvValsPC(path+"/"+"burnedMixAvVals.PC");

globalMixAvValsPC   << "Theta [cad]" 
                    << "\t" << "P [Pa]"                     // 2 - Pressure 
                    << "\t" << "V [m3]"                     // 3 - Volume 
                    << "\t" << "mass [kg]"                  // 4 - Mass
                    << "\t" << "totEngineMass [kg]"         // 5 - Total engine mass
                    << "\t" << "VBal [%]"                   // 6 - Volume balance 
                    << "\t" << "massBal [%]"                // 7 - Mass balance
                    << endl;
                    
unnburnedMixAvValsPC    << "Theta [cad]"
                        << "\t" << "Pu [Pa]"                    // 2 - Unburned mixture pressure 
                        << "\t" << "Vu [m3]"                    // 3 - Unburned volume 
                        << "\t" << "massU [kg]"                 // 4 - Unburned mass 
                        << "\t" << "Tu [K]"                     // 5 - Unburned mixture temperature
                        << "\t" << "fracVu [-]"                 // 6 - Unburned volume fraction 
                        << "\t" << "fracMassU [-]"              // 7 - Unburned mass fraction 
                        << endl;
                    
burnedMixAvValsPC       << "Theta [cad]"
                        << "\t" << "Pb [Pa]"                    // 2 - Burned mixture pressure 
                        << "\t" << "Vb [m3]"                    // 3 - Burned volume 
                        << "\t" << "massB [kg]"                 // 4 - Burned mass 
                        << "\t" << "Tb [K]"                     // 5 - Burned mixture temperature
                        << "\t" << "fracVb [-]"                 // 6 - Burned volume fraction 
                        << "\t" << "fracMassB [-]"              // 7 - Burned mass fraction 
                        << endl;
                        
                        
//-- Main-chamber    
OFstream globalMixAvValsMC(path+"/"+"globalMixAvVals.MC");
OFstream unnburnedMixAvValsMC(path+"/"+"unburnedMixAvVals.MC");
OFstream burnedMixAvValsMC(path+"/"+"burnedMixAvVals.MC");

globalMixAvValsMC   << "Theta [cad]" 
                    << "\t" << "P [Pa]"                     // 2 - Pressure 
                    << "\t" << "V [m3]"                     // 3 - Volume 
                    << "\t" << "mass [kg]"                  // 4 - Mass
                    << "\t" << "totEngineMass [kg]"         // 5 - Total engine mass
                    << "\t" << "VBal [%]"                   // 6 - Volume balance 
                    << "\t" << "massBal [%]"                // 7 - Mass balance
                    << endl;
                    
unnburnedMixAvValsMC    << "Theta [cad]"
                        << "\t" << "Pu [Pa]"                    // 2 - Unburned mixture pressure 
                        << "\t" << "Vu [m3]"                    // 3 - Unburned volume 
                        << "\t" << "massU [kg]"                 // 4 - Unburned mass 
                        << "\t" << "Tu [K]"                     // 5 - Unburned mixture temperature
                        << "\t" << "fracVu [-]"                 // 6 - Unburned volume fraction 
                        << "\t" << "fracMassU [-]"              // 7 - Unburned mass fraction 
                        << endl;
                    
burnedMixAvValsMC       << "Theta [cad]"
                        << "\t" << "Pb [Pa]"                    // 2 - Burned mixture pressure 
                        << "\t" << "Vb [m3]"                    // 3 - Burned volume 
                        << "\t" << "massB [kg]"                 // 4 - Burned mass 
                        << "\t" << "Tb [K]"                     // 5 - Burned mixture temperature
                        << "\t" << "fracVb [-]"                 // 6 - Burned volume fraction 
                        << "\t" << "fracMassB [-]"              // 7 - Burned mass fraction 
                        << endl;
                        
                        
//-- Cylinder cells - Closed valves domain  
OFstream globalMixAvValsCyl(path+"/"+"globalMixAvVals.Cyl");
OFstream unnburnedMixAvValsCyl(path+"/"+"unburnedMixAvVals.Cyl");
OFstream burnedMixAvValsCyl(path+"/"+"burnedMixAvVals.Cyl");

globalMixAvValsCyl   << "Theta [cad]" 
                    << "\t" << "P [Pa]"                     // 2 - Pressure 
                    << "\t" << "V [m3]"                     // 3 - Volume 
                    << "\t" << "mass [kg]"                  // 4 - Mass
                    << "\t" << "totEngineMass [kg]"         // 5 - Total engine mass
                    << "\t" << "VBal [%]"                   // 6 - Volume balance 
                    << "\t" << "massBal [%]"                // 7 - Mass balance
                    << endl;
                    
unnburnedMixAvValsCyl    << "Theta [cad]"
                        << "\t" << "Pu [Pa]"                    // 2 - Unburned mixture pressure 
                        << "\t" << "Vu [m3]"                    // 3 - Unburned volume 
                        << "\t" << "massU [kg]"                 // 4 - Unburned mass 
                        << "\t" << "Tu [K]"                     // 5 - Unburned mixture temperature
                        << "\t" << "fracVu [-]"                 // 6 - Unburned volume fraction 
                        << "\t" << "fracMassU [-]"              // 7 - Unburned mass fraction 
                        << endl;
                    
burnedMixAvValsCyl       << "Theta [cad]"
                        << "\t" << "Pb [Pa]"                    // 2 - Burned mixture pressure 
                        << "\t" << "Vb [m3]"                    // 3 - Burned volume 
                        << "\t" << "massB [kg]"                 // 4 - Burned mass 
                        << "\t" << "Tb [K]"                     // 5 - Burned mixture temperature
                        << "\t" << "fracVb [-]"                 // 6 - Burned volume fraction 
                        << "\t" << "fracMassB [-]"              // 7 - Burned mass fraction 
                        << endl;
