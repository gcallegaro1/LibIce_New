/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Namespace


Description




Description


SourceFiles
    getVirtualSpeciesComposition.C

\*---------------------------------------------------------------------------*/

#include "getVirtualSpeciesComposition.H"
#include "simpleMatrix.H"

namespace Foam
{


    scalarField getVirtualSpeciesComposition
    (
        scalar cFuel,
        scalar hFuel,
        scalar stoichiometricMixtureFraction,
        scalar Z,
        scalar T,
        scalar p,
        const scalarField& Y,
        const PtrList<scalarField>& specieInfo,
        const PtrList<gasHThermoPhysics>& gasProperties,
        const labelList& virtualFuelIndexes
    )
    {

        scalarField virtualY(nVirtualSpecies, 0);

        label fuelIndex = virtualFuelIndexes[virtualIndexing::fuel];
        label co2Index = virtualFuelIndexes[virtualIndexing::CO2];
        label h2oIndex = virtualFuelIndexes[virtualIndexing::H2O];
        label o2Index = virtualFuelIndexes[virtualIndexing::O2];
        label n2Index = virtualFuelIndexes[virtualIndexing::N2];
        label coIndex = virtualFuelIndexes[virtualIndexing::CO];
        label h2Index = virtualFuelIndexes[virtualIndexing::H2];

        {
            scalar Ti = T;
            scalar pi = p;
            //scalar zi = Z;

            gasHThermoPhysics mixture = Y[0] / gasProperties[0].W() * gasProperties[0];

            scalar HiFromSpecies = 0.0;
            HiFromSpecies += Y[0] * gasProperties[0].Ha(pi, Ti);

            for(label kk = 1; kk < Y.size(); kk++)
            {
                mixture += Y[kk] / gasProperties[kk].W() * gasProperties[kk];
                HiFromSpecies += Y[kk] * gasProperties[kk].Ha(pi, Ti);
            }

            //scalar Wi = mixture.W();

            scalar Sc = 0.0;
            scalar So = 0.0;
            scalar Sh = 0.0;
            scalar Sn = 0.0;

            scalar sumMol = 0.0;

            scalarField Xi(Y.size(), 0.0);
            scalar molTot = 0;
            forAll(Y, kk)
            {
                Xi[kk] = Y[kk] / gasProperties[kk].W();
                molTot += Xi[kk];
            }

            Xi /= molTot;

            for(label kk = 0; kk < Y.size(); kk++)
            {

                Sc += Xi[kk] * specieInfo[kk][1];
                So += Xi[kk] * specieInfo[kk][2];
                Sh += Xi[kk] * specieInfo[kk][0];
                Sn += Xi[kk] * specieInfo[kk][3];

                sumMol += Y[kk]
                 / gasProperties[kk].W();

            }

            //scalar hi = mixture.ha(pi, Ti);

            scalar Hi = mixture.Ha(pi, Ti);

            //scalar Hsi = mixture.Hs(pi, Ti);


            //scalar Ei = mixture.Ea(pi, Ti);

            //scalar Esi = mixture.Es(pi, Ti);

            scalar Cpi = mixture.Cp(pi, Ti);
            //scalar Cvi = mixture.Cv(pi, Ti);

            //scalar Hci = mixture.Hc();

            //scalar Gi = mixture.G(pi, Ti);

            //scalar newTi = mixture.THa(Hi, pi, 1000.);


            {

                simpleMatrix<scalar> virtualFuelSystem(7, 0, 0);

/*
                virtualFuelSystem[0][0] = cFuel; // fuel on C
                virtualFuelSystem[0][1] = 1.0; // co2 on C
                virtualFuelSystem[0][2] = 0; // h2o on C
                virtualFuelSystem[0][3] = 0; // o2 on C
                virtualFuelSystem[0][4] = 0; // n2 on C
                virtualFuelSystem[0][5] = 1.0; // co on C
                virtualFuelSystem[0][6] = 0; // h2 on C

                virtualFuelSystem[1][0] = hFuel; // fuel on H
                virtualFuelSystem[1][1] = 0.0; // co2 on H
                virtualFuelSystem[1][2] = 2.0; // h2o on H
                virtualFuelSystem[1][3] = 0.0; // o2 on H
                virtualFuelSystem[1][4] = 0; // n2 on H
                virtualFuelSystem[1][5] = 0; // co on H
                virtualFuelSystem[1][6] = 2.0; // h2 on H

                virtualFuelSystem[2][0] = 0.0; // fuel on O
                virtualFuelSystem[2][1] = 2.0; // co2 on O
                virtualFuelSystem[2][2] = 1.0; // h2o on O
                virtualFuelSystem[2][3] = 2.0; // o2 on O
                virtualFuelSystem[2][4] = 0.0; // n2 on O
                virtualFuelSystem[2][5] = 1.0; // co on O
                virtualFuelSystem[2][6] = 0; // h2 on O

                virtualFuelSystem[3][0] = 0.0; // fuel on N
                virtualFuelSystem[3][1] = 0.0; // co2 on N
                virtualFuelSystem[3][2] = 0.0; // h2o on N
                virtualFuelSystem[3][3] = 0.0; // o2 on N
                virtualFuelSystem[3][4] = 2.0; // n2 on N
                virtualFuelSystem[3][5] = 0.0; // co on O
                virtualFuelSystem[3][6] = 0.0; // h2 on O

                // h298
                virtualFuelSystem[4][0] = gasProperties[fuelIndex].W() * (gasProperties[fuelIndex].Hc() - Hci); // fuel
                virtualFuelSystem[4][1] = gasProperties[co2Index].W() * (gasProperties[co2Index].Hc() - Hci); // co2
                virtualFuelSystem[4][2] = gasProperties[h2oIndex].W() * (gasProperties[h2oIndex].Hc() - Hci); // h2o
                virtualFuelSystem[4][3] = gasProperties[o2Index].W() * (gasProperties[o2Index].Hc() - Hci); // o2
                virtualFuelSystem[4][4] = gasProperties[n2Index].W() * (gasProperties[n2Index].Hc() - Hci); // n2
                virtualFuelSystem[4][5] = gasProperties[coIndex].W() * (gasProperties[coIndex].Hc() - Hci); // n2
                virtualFuelSystem[4][6] = gasProperties[h2Index].W() * (gasProperties[h2Index].Hc() - Hci); // n2

                // Cp
                virtualFuelSystem[5][0] = gasProperties[fuelIndex].W() * (gasProperties[fuelIndex].Cp(pi, Ti) - Cpi); // fuel
                virtualFuelSystem[5][1] = gasProperties[co2Index].W() * (gasProperties[co2Index].Cp(pi, Ti) - Cpi); // co2
                virtualFuelSystem[5][2] = gasProperties[h2oIndex].W() * (gasProperties[h2oIndex].Cp(pi, Ti) - Cpi); // h2o
                virtualFuelSystem[5][3] = gasProperties[o2Index].W() * (gasProperties[o2Index].Cp(pi, Ti) - Cpi); // o2
                virtualFuelSystem[5][4] = gasProperties[n2Index].W() * (gasProperties[n2Index].Cp(pi, Ti) - Cpi); // n2
                virtualFuelSystem[5][5] = gasProperties[coIndex].W() * (gasProperties[coIndex].Cp(pi, Ti) - Cpi); // n2
                virtualFuelSystem[5][6] = gasProperties[h2Index].W() * (gasProperties[h2Index].Cp(pi, Ti) - Cpi); // n2


                // Cv
                virtualFuelSystem[6][0] = gasProperties[fuelIndex].W() * (gasProperties[fuelIndex].Cv(pi, Ti) - Cvi); // fuel
                virtualFuelSystem[6][1] = gasProperties[co2Index].W() * (gasProperties[co2Index].Cv(pi, Ti) - Cvi); // co2
                virtualFuelSystem[6][2] = gasProperties[h2oIndex].W() * (gasProperties[h2oIndex].Cv(pi, Ti) - Cvi); // h2o
                virtualFuelSystem[6][3] = gasProperties[o2Index].W() * (gasProperties[o2Index].Cv(pi, Ti) - Cvi); // o2
                virtualFuelSystem[6][4] = gasProperties[n2Index].W() * (gasProperties[n2Index].Cv(pi, Ti) - Cvi); // n2
                virtualFuelSystem[6][5] = gasProperties[coIndex].W() * (gasProperties[coIndex].Cv(pi, Ti) - Cvi); // n2
                virtualFuelSystem[6][6] = gasProperties[h2Index].W() * (gasProperties[h2Index].Cv(pi, Ti) - Cvi); // n2

                virtualFuelSystem.source()[0] = Sc;
                virtualFuelSystem.source()[1] = Sh;
                virtualFuelSystem.source()[2] = So;
                virtualFuelSystem.source()[3] = Sn;
                virtualFuelSystem.source()[4] = 0.0;
                virtualFuelSystem.source()[5] = 0.0;
                virtualFuelSystem.source()[6] = 0.0;
*/

                virtualFuelSystem[0][0] = cFuel; // fuel on C
                virtualFuelSystem[0][1] = 1.0; // co2 on C
                virtualFuelSystem[0][2] = 0; // h2o on C
                virtualFuelSystem[0][3] = 0; // o2 on O
                virtualFuelSystem[0][4] = 0; // n2 on N
                virtualFuelSystem[0][5] = 1.0; // co on C
                virtualFuelSystem[0][6] = 0.0; // h2 on C

                virtualFuelSystem[1][0] = hFuel; // fuel on H
                virtualFuelSystem[1][1] = 0.0; // co2 on H
                virtualFuelSystem[1][2] = 2.0; // h2o on H
                virtualFuelSystem[1][3] = 0.0; // o2 on H
                virtualFuelSystem[1][4] = 0; // n2 on H
                virtualFuelSystem[1][5] = 0.0; // co on H
                virtualFuelSystem[1][6] = 2.0; // h2 on H

                virtualFuelSystem[2][0] = 0.0; // fuel on O
                virtualFuelSystem[2][1] = 2.0; // co2 on O
                virtualFuelSystem[2][2] = 1.0; // h2o on O
                virtualFuelSystem[2][3] = 2.0; // o2 on O
                virtualFuelSystem[2][4] = 0.0; // n2 on O
                virtualFuelSystem[2][5] = 1.0; // co on O
                virtualFuelSystem[2][6] = 0.0; // h2 on O

                virtualFuelSystem[3][0] = 0.0; // fuel on N
                virtualFuelSystem[3][1] = 0.0; // co2 on N
                virtualFuelSystem[3][2] = 0.0; // h2o on N
                virtualFuelSystem[3][3] = 0.0; // o2 on N
                virtualFuelSystem[3][4] = 2.0; // n2 on N
                virtualFuelSystem[3][5] = 0.0; // co on N
                virtualFuelSystem[3][6] = 0.0; // h2 on N

                virtualFuelSystem[4][0] = 1.0; // fuel on sumY
                virtualFuelSystem[4][1] = 1.0; // co2 on sumY
                virtualFuelSystem[4][2] = 1.0; // h2o on sumY
                virtualFuelSystem[4][3] = 1.0; // o2 on sumY
                virtualFuelSystem[4][4] = 1.0; // n2 on sumY
                virtualFuelSystem[4][5] = 1.0; // co on sumY
                virtualFuelSystem[4][6] = 1.0; // h2 on sumY

                virtualFuelSystem[5][0] = gasProperties[fuelIndex].W() * (gasProperties[fuelIndex].Ha(pi, Ti) - Hi); // fuel
                virtualFuelSystem[5][1] = gasProperties[co2Index].W() * (gasProperties[co2Index].Ha(pi, Ti) - Hi); // co2
                virtualFuelSystem[5][2] = gasProperties[h2oIndex].W() * (gasProperties[h2oIndex].Ha(pi, Ti) - Hi); // h2o
                virtualFuelSystem[5][3] = gasProperties[o2Index].W() * (gasProperties[o2Index].Ha(pi, Ti) - Hi); // o2
                virtualFuelSystem[5][4] = gasProperties[n2Index].W() * (gasProperties[n2Index].Ha(pi, Ti) - Hi); // n2
                virtualFuelSystem[5][5] = gasProperties[coIndex].W() * (gasProperties[coIndex].Ha(pi, Ti) - Hi); // co
                virtualFuelSystem[5][6] = gasProperties[h2Index].W() * (gasProperties[h2Index].Ha(pi, Ti) - Hi); // h2

                virtualFuelSystem[6][0] = gasProperties[fuelIndex].W() * (gasProperties[fuelIndex].Cp(pi, Ti) - Cpi); // fuel
                virtualFuelSystem[6][1] = gasProperties[co2Index].W() * (gasProperties[co2Index].Cp(pi, Ti) - Cpi); // co2
                virtualFuelSystem[6][2] = gasProperties[h2oIndex].W() * (gasProperties[h2oIndex].Cp(pi, Ti) - Cpi); // h2o
                virtualFuelSystem[6][3] = gasProperties[o2Index].W() * (gasProperties[o2Index].Cp(pi, Ti) - Cpi); // o2
                virtualFuelSystem[6][4] = gasProperties[n2Index].W() * (gasProperties[n2Index].Cp(pi, Ti) - Cpi); // n2
                virtualFuelSystem[6][5] = gasProperties[coIndex].W() * (gasProperties[coIndex].Cp(pi, Ti) - Cpi); // co
                virtualFuelSystem[6][6] = gasProperties[h2Index].W() * (gasProperties[h2Index].Cp(pi, Ti) - Cpi); // h2

                virtualFuelSystem.source()[0] = Sc;
                virtualFuelSystem.source()[1] = Sh;
                virtualFuelSystem.source()[2] = So;
                virtualFuelSystem.source()[3] = Sn;
                virtualFuelSystem.source()[4] = 1.0; // SumY = 1.0
                virtualFuelSystem.source()[5] = 0;
                virtualFuelSystem.source()[6] = 0;


                scalarField virtualFuelX = virtualFuelSystem.LUsolve();

                scalar virtualFueli = max(0,(virtualFuelX[0]));
                scalar virtualCO2i = max(0,(virtualFuelX[1]));
                scalar virtualH2Oi = max(0,(virtualFuelX[2]));
                scalar virtualO2i = max(0,(virtualFuelX[3]));
                scalar virtualN2i = max(0,(virtualFuelX[4]));
                scalar virtualCOi = max(0,(virtualFuelX[5]));
                scalar virtualH2i = max(0,(virtualFuelX[6]));


                scalar totMass =  virtualFueli*gasProperties[fuelIndex].W()
                                + virtualCO2i*gasProperties[co2Index].W()
                                + virtualH2Oi*gasProperties[h2oIndex].W()
                                + virtualO2i*gasProperties[o2Index].W()
                                + virtualN2i*gasProperties[n2Index].W()
                                + virtualCOi*gasProperties[coIndex].W()
                                + virtualH2i*gasProperties[h2Index].W() ;


                virtualY[virtualIndexing::fuel] = virtualFueli*gasProperties[fuelIndex].W()/totMass;
                virtualY[virtualIndexing::CO2] = virtualCO2i*gasProperties[co2Index].W()/totMass;
                virtualY[virtualIndexing::H2O] = virtualH2Oi*gasProperties[h2oIndex].W()/totMass;
                virtualY[virtualIndexing::O2] = virtualO2i*gasProperties[o2Index].W()/totMass;
                virtualY[virtualIndexing::N2] = virtualN2i*gasProperties[n2Index].W()/totMass;
                virtualY[virtualIndexing::CO] = virtualCOi*gasProperties[coIndex].W()/totMass;
                virtualY[virtualIndexing::H2] = virtualH2i*gasProperties[h2Index].W()/totMass;

/*
                gasHThermoPhysics virtualMixture = virtualY[virtualIndexing::fuel] / gasProperties[fuelIndex].W() * gasProperties[fuelIndex]+
                                            virtualY[virtualIndexing::CO2] /gasProperties[co2Index].W() * gasProperties[co2Index]+
                                            virtualY[virtualIndexing::O2] /gasProperties[o2Index].W() * gasProperties[o2Index]+
                                            virtualY[virtualIndexing::H2O] /gasProperties[h2oIndex].W() * gasProperties[h2oIndex]+
                                            virtualY[virtualIndexing::CO] /gasProperties[coIndex].W() * gasProperties[coIndex]+
                                            virtualY[virtualIndexing::H2] /gasProperties[h2Index].W() * gasProperties[h2Index]+
                                            virtualY[virtualIndexing::N2] /gasProperties[n2Index].W() * gasProperties[n2Index];

*/
//                Info << "Ti = " <<  Ti << ", mixture Ti = " << virtualMixture.THa(Hi, pi, 1000.0) << endl;

//                Info << "R cpcv = " <<  mixture.Cp(pi, Ti)/mixture.Cv(pi, Ti)
//                     << ", V cpcv = " << virtualMixture.Cp(pi, Ti)/virtualMixture.Cv(pi, Ti)  << endl;

            }


        }

        return virtualY;

    }

}
