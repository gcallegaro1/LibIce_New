
        gasHThermoPhysics productsAtEqt = 0.0 * gasProperties[co2Index];

        // Iteration loop for adiabatic flame temperature
        for (int j=0; j<20; j++)
        {

            if (j > 0)
            {

//                Info << "pre coMoles, eqft = " << eqfT << endl;

                coMoles = co2Moles*
                    min
                    (
                        CO2BreakUp.Kn(p0, eqfT, NMoles)
                       /::sqrt(max(o2Res, 1e-3)),
                        1.0
                    );

//                Info << "pre h2Moles" << endl;


                h2Moles = h2oMoles*
                    min
                    (
                        H2OBreakUp.Kn(p0, eqfT, NMoles)
                       /::sqrt(max(o2Res, 1e-3)),
                        1.0
                    );

//                Info << "end reactions" << endl;



            }

            co2Moles = co2Init - coMoles;
            h2oMoles = h2oInit - h2Moles;
            o2Res = 0.5 * totOxygen - 0.5*coMoles - 0.5*h2oMoles - co2Moles;
/*
            Info << "co2Moles = " << co2Moles << ", co2Prod = " << co2Prod << endl;
            Info << "h2oMoles = " << h2oMoles << ", h2oProd = " << h2oProd << endl;
            Info << "o2Res = " << o2Res << ", o2Res = " << o2Res << endl;
            Info << "coMoles = " << coMoles  << endl;
            Info << "h2Moles = " << h2Moles  << endl;
            Info << "fRes = " << fRes << ", fRes = " << fRes << endl;
            Info << "n2Res = " << n2Res << ", n2Res = " << n2Res << endl;
*/
            productsAtEqt =
            (
                co2Moles * gasProperties[co2Index] +
                h2oMoles * gasProperties[h2oIndex] +
                o2Res * gasProperties[o2Index] +
                n2Res * gasProperties[n2Index] +
                fRes*fuelSpecie +
                coMoles*gasProperties[coIndex] +
                h2Moles*gasProperties[h2Index]
            );

//            Info << "haReact = " << haReact << ", (reactants.Ha(p0, T0) = " << (reactants.Ha(p0, T0)) << endl;

            scalar eqfTNew = productsAtEqt.THa(reactants.Ha(p0, Tflamelet[celli]), p0, adfT);

            if (j==0)
            {
                adfT = eqfTNew;
            }
            else
            {
                eqfT = 0.5*
                (
                    eqfT
                  + eqfTNew
                );
            }
//            Info << "eqfT = " << eqfT << ", adfT = " << adfT  << ", eqfTNew = " << eqfTNew << endl;
        }
