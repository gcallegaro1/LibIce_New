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

\*---------------------------------------------------------------------------*/

#include "RIF.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "zeroGradientFvPatchFields.H"
#include "simpleMatrix.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace regionModels
{
namespace flameletCombustionModels
{

void RIF::getVirtualSpeciesComposition
(
    scalar cFuel,
    scalar hFuel,
    scalar oFuel,
    scalar nFuel,
    scalar stoichiometricMixtureFraction
)
{

    scalar maxFuelErr = 0;
    scalar maxCOErr = 0;
    scalar maxCO2Err = 0;
    scalar maxH2OErr = 0;
    scalar maxN2Err = 0;
    scalar maxO2Err = 0;


    forAll(rho_, RIFcelli)
    {
        scalar Ti = T_[RIFcelli];
        scalar pi = p_[RIFcelli];

        //gasHThermoPhysics mixture = Y_[0][RIFcelli] / gasProperties_[0].W() * gasProperties_[0];
        gasHThermoPhysics mixture = Y_[0][RIFcelli] * gasProperties_[0];

        scalar HiFromSpecies = 0.0;
        HiFromSpecies += Y_[0][RIFcelli] * gasProperties_[0].Ha(pi, Ti);

        for(label kk = 1; kk < Y_.size(); kk++)
        {
            //mixture += Y_[kk][RIFcelli] / gasProperties_[kk].W() * gasProperties_[kk];
            mixture += Y_[kk][RIFcelli] * gasProperties_[kk];
            HiFromSpecies += Y_[kk][RIFcelli] * gasProperties_[kk].Ha(pi, Ti);
        }

        //scalar Wi = mixture.W();

        scalar Sc = 0.0;
        scalar So = 0.0;
        scalar Sh = 0.0;
        scalar Sn = 0.0;

        scalar sumMol = 0.0;

        scalarField Xi(Y_.size(), 0.0);
        scalar molTot = 0;
        forAll(Y_, kk)
        {
            Xi[kk] = Y_[kk][RIFcelli] / gasProperties_[kk].W();
            molTot += Xi[kk];
        }

        Xi /= molTot;

        for(label kk = 0; kk < Y_.size(); kk++)
        {

            Sc += Xi[kk] * spInfo_[kk][1];
            So += Xi[kk] * spInfo_[kk][2];
            Sh += Xi[kk] * spInfo_[kk][0];
            Sn += Xi[kk] * spInfo_[kk][3];

            sumMol += Y_[kk][RIFcelli] / gasProperties_[kk].W();

        }

        //scalar hi = mixture.ha(pi, Ti);


        scalar Hi = mixture.Ha(pi, Ti);

        scalar Cpi = mixture.Cp(pi, Ti);
        scalar Cvi = mixture.Cv(pi, Ti);

        //scalar Gi = mixture.G(pi, Ti);

        scalar Ki = Cpi / Cvi;

        //scalar newTi = mixture.THa(Hi, pi, 1000.);

        //Info << "Hi = " << Hi << ", HiFromSpecies = " << HiFromSpecies << endl;

        scalar zi = regionMesh().cellCentres()[RIFcelli].x();

        //Info << "Ti = " << Ti << ", Zi = " << zi << endl;

        if(zi < coeffZStoichForVirtualSpecies_ * stoichiometricMixtureFraction)
        {

            simpleMatrix<scalar> virtualFuelSystem(7, 0, 0);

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

            virtualFuelSystem[2][0] = oFuel; // fuel on O
            virtualFuelSystem[2][1] = 2.0; // co2 on O
            virtualFuelSystem[2][2] = 1.0; // h2o on O
            virtualFuelSystem[2][3] = 2.0; // o2 on O
            virtualFuelSystem[2][4] = 0.0; // n2 on O
            virtualFuelSystem[2][5] = 1.0; // co on O
            virtualFuelSystem[2][6] = 0.0; // h2 on O

            virtualFuelSystem[3][0] = nFuel; // fuel on N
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

/*

            virtualFuelSystem[4][0] = gasProperties_[fuelIndex_].W() * (gasProperties_[fuelIndex_].Cv(pi, Ti) - Cvi); // fuel
            virtualFuelSystem[4][1] = gasProperties_[co2Index_].W() * (gasProperties_[co2Index_].Cv(pi, Ti) - Cvi); // co2
            virtualFuelSystem[4][2] = gasProperties_[h2oIndex_].W() * (gasProperties_[h2oIndex_].Cv(pi, Ti) - Cvi); // h2o
            virtualFuelSystem[4][3] = gasProperties_[o2Index_].W() * (gasProperties_[o2Index_].Cv(pi, Ti) - Cvi); // o2
            virtualFuelSystem[4][4] = gasProperties_[n2Index_].W() * (gasProperties_[n2Index_].Cv(pi, Ti) - Cvi); // n2
            virtualFuelSystem[4][5] = gasProperties_[coIndex_].W() * (gasProperties_[coIndex_].Cv(pi, Ti) - Cvi); // co
            virtualFuelSystem[4][6] = gasProperties_[h2Index_].W() * (gasProperties_[h2Index_].Cv(pi, Ti) - Cvi); // h2

            virtualFuelSystem[4][0] = gasProperties_[fuelIndex_].W() * (gasProperties_[fuelIndex_].G(pi, Ti) - Gi); // fuel
            virtualFuelSystem[4][1] = gasProperties_[co2Index_].W() * (gasProperties_[co2Index_].G(pi, Ti) - Gi); // co2
            virtualFuelSystem[4][2] = gasProperties_[h2oIndex_].W() * (gasProperties_[h2oIndex_].G(pi, Ti) - Gi); // h2o
            virtualFuelSystem[4][3] = gasProperties_[o2Index_].W() * (gasProperties_[o2Index_].G(pi, Ti) - Gi); // o2
            virtualFuelSystem[4][4] = gasProperties_[n2Index_].W() * (gasProperties_[n2Index_].G(pi, Ti) - Gi); // n2
            virtualFuelSystem[4][5] = gasProperties_[coIndex_].W() * (gasProperties_[coIndex_].G(pi, Ti) - Gi); // co
            virtualFuelSystem[4][6] = gasProperties_[h2Index_].W() * (gasProperties_[h2Index_].G(pi, Ti) - Gi); // h2
*/

            virtualFuelSystem[5][0] = gasProperties_[fuelIndex_].W() * (gasProperties_[fuelIndex_].Ha(pi, Ti) - Hi); // fuel
            virtualFuelSystem[5][1] = gasProperties_[co2Index_].W() * (gasProperties_[co2Index_].Ha(pi, Ti) - Hi); // co2
            virtualFuelSystem[5][2] = gasProperties_[h2oIndex_].W() * (gasProperties_[h2oIndex_].Ha(pi, Ti) - Hi); // h2o
            virtualFuelSystem[5][3] = gasProperties_[o2Index_].W() * (gasProperties_[o2Index_].Ha(pi, Ti) - Hi); // o2
            virtualFuelSystem[5][4] = gasProperties_[n2Index_].W() * (gasProperties_[n2Index_].Ha(pi, Ti) - Hi); // n2
            virtualFuelSystem[5][5] = gasProperties_[coIndex_].W() * (gasProperties_[coIndex_].Ha(pi, Ti) - Hi); // co
            virtualFuelSystem[5][6] = gasProperties_[h2Index_].W() * (gasProperties_[h2Index_].Ha(pi, Ti) - Hi); // h2

            if(!useCpCvRatioInVirtualSpecies_)
            {
                virtualFuelSystem[6][0] = gasProperties_[fuelIndex_].W() * (gasProperties_[fuelIndex_].Cp(pi, Ti) - Cpi); // fuel
                virtualFuelSystem[6][1] = gasProperties_[co2Index_].W() * (gasProperties_[co2Index_].Cp(pi, Ti) - Cpi); // co2
                virtualFuelSystem[6][2] = gasProperties_[h2oIndex_].W() * (gasProperties_[h2oIndex_].Cp(pi, Ti) - Cpi); // h2o
                virtualFuelSystem[6][3] = gasProperties_[o2Index_].W() * (gasProperties_[o2Index_].Cp(pi, Ti) - Cpi); // o2
                virtualFuelSystem[6][4] = gasProperties_[n2Index_].W() * (gasProperties_[n2Index_].Cp(pi, Ti) - Cpi); // n2
                virtualFuelSystem[6][5] = gasProperties_[coIndex_].W() * (gasProperties_[coIndex_].Cp(pi, Ti) - Cpi); // co
                virtualFuelSystem[6][6] = gasProperties_[h2Index_].W() * (gasProperties_[h2Index_].Cp(pi, Ti) - Cpi); // h2
            }
            else
            {
                virtualFuelSystem[6][0] = (gasProperties_[fuelIndex_].cp(pi, Ti) - gasProperties_[fuelIndex_].cv(pi, Ti)*Ki); // fuel
                virtualFuelSystem[6][1] = (gasProperties_[co2Index_].cp(pi, Ti) - gasProperties_[fuelIndex_].cv(pi, Ti)*Ki); // co2
                virtualFuelSystem[6][2] = (gasProperties_[h2oIndex_].cp(pi, Ti) - gasProperties_[fuelIndex_].cv(pi, Ti)*Ki); // h2o
                virtualFuelSystem[6][3] = (gasProperties_[o2Index_].cp(pi, Ti) - gasProperties_[fuelIndex_].cv(pi, Ti)*Ki); // o2
                virtualFuelSystem[6][4] = (gasProperties_[n2Index_].cp(pi, Ti) - gasProperties_[fuelIndex_].cv(pi, Ti)*Ki); // n2
                virtualFuelSystem[6][5] = (gasProperties_[coIndex_].cp(pi, Ti) - gasProperties_[fuelIndex_].cv(pi, Ti)*Ki); // co
                virtualFuelSystem[6][6] = (gasProperties_[h2Index_].cp(pi, Ti) - gasProperties_[fuelIndex_].cv(pi, Ti)*Ki); // h2
            }

            virtualFuelSystem.source()[0] = Sc;
            virtualFuelSystem.source()[1] = Sh;
            virtualFuelSystem.source()[2] = So;
            virtualFuelSystem.source()[3] = Sn;
            virtualFuelSystem.source()[4] = 1.0; // SumY = 1.0
//            virtualFuelSystem.source()[4] = 0;
            virtualFuelSystem.source()[5] = 0;
            virtualFuelSystem.source()[6] = 0;

            scalarField virtualFuelX = virtualFuelSystem.LUsolve();

            scalar virtualFueli = (virtualFuelX[0]);
            scalar virtualCO2i = (virtualFuelX[1]);
            scalar virtualH2Oi = (virtualFuelX[2]);
            scalar virtualO2i = (virtualFuelX[3]);
            scalar virtualN2i = (virtualFuelX[4]);
            scalar virtualCOi = (virtualFuelX[5]);
            scalar virtualH2i = (virtualFuelX[6]);

            scalar totMass =  virtualFueli*gasProperties_[fuelIndex_].W()
                            + virtualCO2i*gasProperties_[co2Index_].W()
                            + virtualH2Oi*gasProperties_[h2oIndex_].W()
                            + virtualO2i*gasProperties_[o2Index_].W()
                            + virtualN2i*gasProperties_[n2Index_].W()
                            + virtualH2i*gasProperties_[h2Index_].W()
                            + virtualCOi*gasProperties_[coIndex_].W() ;


            virtualFuelZ_[RIFcelli] = virtualFueli*gasProperties_[fuelIndex_].W()/totMass;
            virtualCO2Z_[RIFcelli] = virtualCO2i*gasProperties_[co2Index_].W()/totMass;
            virtualH2OZ_[RIFcelli] = virtualH2Oi*gasProperties_[h2oIndex_].W()/totMass;
            virtualO2Z_[RIFcelli] = virtualO2i*gasProperties_[o2Index_].W()/totMass;
            virtualN2Z_[RIFcelli] = virtualN2i*gasProperties_[n2Index_].W()/totMass;
            virtualCOZ_[RIFcelli] = virtualCOi*gasProperties_[coIndex_].W()/totMass;
            virtualH2Z_[RIFcelli] = virtualH2i*gasProperties_[h2Index_].W()/totMass;


/*
            Info << "\n" << endl;
            Info << "virtualFuelZ = " << virtualFuelZ_[RIFcelli] << ", Y = " << Y_[fuelIndex_][RIFcelli] << endl;
            Info << "virtualCO2Z = " << virtualCO2Z_[RIFcelli] << ", Y = " << Y_[co2Index_][RIFcelli] <<  endl;
            Info << "virtualH2OZ = " << virtualH2OZ_[RIFcelli] << ", Y = " << Y_[h2oIndex_][RIFcelli] << endl;
            Info << "virtualO2Z = " << virtualO2Z_[RIFcelli] << ", Y = " << Y_[o2Index_][RIFcelli] << endl;
            Info << "virtualN2Z = " << virtualN2Z_[RIFcelli] << ", Y = " << Y_[n2Index_][RIFcelli] << endl;
            Info << "virtualCOZ = " << virtualCOZ_[RIFcelli] << ", Y = " << Y_[coIndex_][RIFcelli] << endl;
            Info << "virtualH2Z = " << virtualH2Z_[RIFcelli] << ", Y = " << Y_[h2Index_][RIFcelli] << endl;
*/
        }
        else
        {

            simpleMatrix<scalar> virtualFuelSystem(6, 0, 0);

            virtualFuelSystem[0][0] = cFuel; // fuel on C
            virtualFuelSystem[0][1] = 0; // h2o on C
            virtualFuelSystem[0][2] = 0; // o2 on O
            virtualFuelSystem[0][3] = 0; // n2 on N
            virtualFuelSystem[0][4] = 1.0; // co on C
            virtualFuelSystem[0][5] = 0.0; // h2 on C

            virtualFuelSystem[1][0] = hFuel; // fuel on H
            virtualFuelSystem[1][1] = 2.0; // h2o on H
            virtualFuelSystem[1][2] = 0.0; // o2 on H
            virtualFuelSystem[1][3] = 0; // n2 on H
            virtualFuelSystem[1][4] = 0.0; // co on H
            virtualFuelSystem[1][5] = 2.0; // h2 on H

            virtualFuelSystem[2][0] = oFuel; // fuel on O
            virtualFuelSystem[2][1] = 1.0; // h2o on O
            virtualFuelSystem[2][2] = 2.0; // o2 on O
            virtualFuelSystem[2][3] = 0.0; // n2 on O
            virtualFuelSystem[2][4] = 1.0; // co on O
            virtualFuelSystem[2][5] = 0.0; // h2 on O

            virtualFuelSystem[3][0] = nFuel; // fuel on N
            virtualFuelSystem[3][1] = 0.0; // h2o on N
            virtualFuelSystem[3][2] = 0.0; // o2 on N
            virtualFuelSystem[3][3] = 2.0; // n2 on N
            virtualFuelSystem[3][4] = 0.0; // co on N
            virtualFuelSystem[3][5] = 0.0; // h2 on N

            virtualFuelSystem[4][0] = 1.0; // fuel on sumY
            virtualFuelSystem[4][1] = 1.0; // h2o on sumY
            virtualFuelSystem[4][2] = 1.0; // o2 on sumY
            virtualFuelSystem[4][3] = 1.0; // n2 on sumY
            virtualFuelSystem[4][4] = 1.0; // co on sumY
            virtualFuelSystem[4][5] = 1.0; // h2 on sumY

            virtualFuelSystem[5][0] = gasProperties_[fuelIndex_].W() * (gasProperties_[fuelIndex_].Ha(pi, Ti) - Hi); // fuel
            virtualFuelSystem[5][1] = gasProperties_[h2oIndex_].W() * (gasProperties_[h2oIndex_].Ha(pi, Ti) - Hi); // h2o
            virtualFuelSystem[5][2] = gasProperties_[o2Index_].W() * (gasProperties_[o2Index_].Ha(pi, Ti) - Hi); // o2
            virtualFuelSystem[5][3] = gasProperties_[n2Index_].W() * (gasProperties_[n2Index_].Ha(pi, Ti) - Hi); // n2
            virtualFuelSystem[5][4] = gasProperties_[coIndex_].W() * (gasProperties_[coIndex_].Ha(pi, Ti) - Hi); // co
            virtualFuelSystem[5][5] = gasProperties_[h2Index_].W() * (gasProperties_[h2Index_].Ha(pi, Ti) - Hi); // co


            virtualFuelSystem.source()[0] = Sc;
            virtualFuelSystem.source()[1] = Sh;
            virtualFuelSystem.source()[2] = So;
            virtualFuelSystem.source()[3] = Sn;
            virtualFuelSystem.source()[4] = 1.0; // SumY = 1.0
            virtualFuelSystem.source()[5] = 0;

            scalarField virtualFuelX = virtualFuelSystem.LUsolve();

            scalar virtualFueli = (virtualFuelX[0]);
            scalar virtualH2Oi = (virtualFuelX[1]);
            scalar virtualO2i = (virtualFuelX[2]);
            scalar virtualN2i = (virtualFuelX[3]);
            scalar virtualCOi = (virtualFuelX[4]);
            scalar virtualH2i = (virtualFuelX[5]);
            scalar virtualCO2i = 0.0;

            scalar totMass =  virtualFueli*gasProperties_[fuelIndex_].W()
                            + virtualCO2i*gasProperties_[co2Index_].W()
                            + virtualH2Oi*gasProperties_[h2oIndex_].W()
                            + virtualO2i*gasProperties_[o2Index_].W()
                            + virtualN2i*gasProperties_[n2Index_].W()
                            + virtualH2i*gasProperties_[h2Index_].W()
                            + virtualCOi*gasProperties_[coIndex_].W() ;


            virtualFuelZ_[RIFcelli] = virtualFueli*gasProperties_[fuelIndex_].W()/totMass;
            virtualCO2Z_[RIFcelli] = virtualCO2i*gasProperties_[co2Index_].W()/totMass;
            virtualH2OZ_[RIFcelli] = virtualH2Oi*gasProperties_[h2oIndex_].W()/totMass;
            virtualO2Z_[RIFcelli] = virtualO2i*gasProperties_[o2Index_].W()/totMass;
            virtualN2Z_[RIFcelli] = virtualN2i*gasProperties_[n2Index_].W()/totMass;
            virtualCOZ_[RIFcelli] = virtualCOi*gasProperties_[coIndex_].W()/totMass;
            virtualH2Z_[RIFcelli] = virtualH2i*gasProperties_[h2Index_].W()/totMass;

        }




        if(mag(virtualFuelZ_[RIFcelli] - Y_[fuelIndex_][RIFcelli] ) > maxFuelErr)
        {
            maxFuelErr = mag(virtualFuelZ_[RIFcelli] - Y_[fuelIndex_][RIFcelli] );
        }
        if(mag(virtualCO2Z_[RIFcelli] - Y_[co2Index_][RIFcelli] ) > maxCO2Err)
        {
            maxCO2Err = mag(virtualCO2Z_[RIFcelli] - Y_[co2Index_][RIFcelli] );
        }
        if(mag(virtualH2OZ_[RIFcelli] - Y_[h2oIndex_][RIFcelli] ) > maxH2OErr)
        {
            maxH2OErr = mag(virtualH2OZ_[RIFcelli] - Y_[h2oIndex_][RIFcelli] );
        }
        if(mag(virtualO2Z_[RIFcelli] - Y_[o2Index_][RIFcelli] ) > maxO2Err)
        {
            maxO2Err = mag(virtualO2Z_[RIFcelli] - Y_[o2Index_][RIFcelli] );
        }
        if(mag(virtualN2Z_[RIFcelli] - Y_[n2Index_][RIFcelli] ) > maxN2Err)
        {
            maxN2Err = mag(virtualN2Z_[RIFcelli] - Y_[n2Index_][RIFcelli] );
        }
        if(mag(virtualCOZ_[RIFcelli] - Y_[coIndex_][RIFcelli] ) > maxCOErr)
        {
            maxCOErr = mag(virtualCOZ_[RIFcelli] - Y_[coIndex_][RIFcelli] );
        }

    }

    volScalarField::Boundary& bvirtualFuelZ = virtualFuelZ_.boundaryFieldRef();
    volScalarField::Boundary& bvirtualCO2Z = virtualCO2Z_.boundaryFieldRef();
    volScalarField::Boundary& bvirtualH2OZ = virtualH2OZ_.boundaryFieldRef();
    volScalarField::Boundary& bvirtualO2Z = virtualO2Z_.boundaryFieldRef();
    volScalarField::Boundary& bvirtualN2Z = virtualN2Z_.boundaryFieldRef();
    volScalarField::Boundary& bvirtualCOZ = virtualCOZ_.boundaryFieldRef();
    volScalarField::Boundary& bvirtualH2Z = virtualH2Z_.boundaryFieldRef();

    forAll(rho_.boundaryField(), patchi)
    {
        forAll(rho_.boundaryField()[patchi], rifFacei)
        {
            scalar Ti = T_.boundaryField()[patchi][rifFacei];
            scalar pi = p_.boundaryField()[patchi][rifFacei];

            //gasHThermoPhysics mixture = Y_[0].boundaryField()[patchi][rifFacei] / gasProperties_[0].W() * gasProperties_[0];
            gasHThermoPhysics mixture = Y_[0].boundaryField()[patchi][rifFacei] * gasProperties_[0];

            scalar HiFromSpecies = 0.0;
            HiFromSpecies += Y_[0].boundaryField()[patchi][rifFacei] * gasProperties_[0].Ha(pi, Ti);

            for(label kk = 1; kk < Y_.size(); kk++)
            {
                //mixture += Y_[kk].boundaryField()[patchi][rifFacei] / gasProperties_[kk].W() * gasProperties_[kk];
                mixture += Y_[kk].boundaryField()[patchi][rifFacei] * gasProperties_[kk];
                HiFromSpecies += Y_[kk].boundaryField()[patchi][rifFacei] * gasProperties_[kk].Ha(pi, Ti);
            }

            //scalar Wi = mixture.W();

            scalar Sc = 0.0;
            scalar So = 0.0;
            scalar Sh = 0.0;
            scalar Sn = 0.0;

            scalar sumMol = 0.0;

            scalarField Xi(Y_.size(), 0.0);
            scalar molTot = 0;
            forAll(Y_, kk)
            {
                Xi[kk] = Y_[kk].boundaryField()[patchi][rifFacei] / gasProperties_[kk].W();
                molTot += Xi[kk];
            }

            Xi /= molTot;

            for(label kk = 0; kk < Y_.size(); kk++)
            {

                Sc += Xi[kk] * spInfo_[kk][1];
                So += Xi[kk] * spInfo_[kk][2];
                Sh += Xi[kk] * spInfo_[kk][0];
                Sn += Xi[kk] * spInfo_[kk][3];

                sumMol += Y_[kk].boundaryField()[patchi][rifFacei] / gasProperties_[kk].W();

            }

            //scalar hi = mixture.ha(pi, Ti);

            //scalar Hi = mixture.Ha(pi, Ti);
            scalar Hi = mixture.Ha(pi, Ti);

            scalar Cpi = mixture.Cp(pi, Ti);

            //scalar Cvi = mixture.Cv(pi, Ti);

            //scalar newTi = mixture.THa(Hi, pi, 1000.);

    //        Info << "Hi = " << Hi << ", HiFromSpecies = " << HiFromSpecies << endl;

            scalar zi = 0.0;
            if(rho_.mesh().boundaryMesh()[patchi].name() == fuelInletName_)
            {
                zi = 1.0;
            }

    //        Info << "Ti = " << Ti << ", Zi = " << zi << endl;

            if(zi < 4.0 * stoichiometricMixtureFraction)
            {

                simpleMatrix<scalar> virtualFuelSystem(7, 0, 0);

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

                virtualFuelSystem[2][0] = oFuel; // fuel on O
                virtualFuelSystem[2][1] = 2.0; // co2 on O
                virtualFuelSystem[2][2] = 1.0; // h2o on O
                virtualFuelSystem[2][3] = 2.0; // o2 on O
                virtualFuelSystem[2][4] = 0.0; // n2 on O
                virtualFuelSystem[2][5] = 1.0; // co on O
                virtualFuelSystem[2][6] = 0.0; // h2 on O

                virtualFuelSystem[3][0] = nFuel; // fuel on N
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

/*
                virtualFuelSystem[4][0] = gasProperties_[fuelIndex_].W() * (gasProperties_[fuelIndex_].Cv(pi, Ti) - Cvi); // fuel
                virtualFuelSystem[4][1] = gasProperties_[co2Index_].W() * (gasProperties_[co2Index_].Cv(pi, Ti) - Cvi); // co2
                virtualFuelSystem[4][2] = gasProperties_[h2oIndex_].W() * (gasProperties_[h2oIndex_].Cv(pi, Ti) - Cvi); // h2o
                virtualFuelSystem[4][3] = gasProperties_[o2Index_].W() * (gasProperties_[o2Index_].Cv(pi, Ti) - Cvi); // o2
                virtualFuelSystem[4][4] = gasProperties_[n2Index_].W() * (gasProperties_[n2Index_].Cv(pi, Ti) - Cvi); // n2
                virtualFuelSystem[4][5] = gasProperties_[coIndex_].W() * (gasProperties_[coIndex_].Cv(pi, Ti) - Cvi); // co
                virtualFuelSystem[4][6] = gasProperties_[h2Index_].W() * (gasProperties_[h2Index_].Cv(pi, Ti) - Cvi); // h2
*/
                virtualFuelSystem[5][0] = gasProperties_[fuelIndex_].W() * (gasProperties_[fuelIndex_].Ha(pi, Ti) - Hi); // fuel
                virtualFuelSystem[5][1] = gasProperties_[co2Index_].W() * (gasProperties_[co2Index_].Ha(pi, Ti) - Hi); // co2
                virtualFuelSystem[5][2] = gasProperties_[h2oIndex_].W() * (gasProperties_[h2oIndex_].Ha(pi, Ti) - Hi); // h2o
                virtualFuelSystem[5][3] = gasProperties_[o2Index_].W() * (gasProperties_[o2Index_].Ha(pi, Ti) - Hi); // o2
                virtualFuelSystem[5][4] = gasProperties_[n2Index_].W() * (gasProperties_[n2Index_].Ha(pi, Ti) - Hi); // n2
                virtualFuelSystem[5][5] = gasProperties_[coIndex_].W() * (gasProperties_[coIndex_].Ha(pi, Ti) - Hi); // co
                virtualFuelSystem[5][6] = gasProperties_[h2Index_].W() * (gasProperties_[h2Index_].Ha(pi, Ti) - Hi); // h2

                virtualFuelSystem[6][0] = gasProperties_[fuelIndex_].W() * (gasProperties_[fuelIndex_].Cp(pi, Ti) - Cpi); // fuel
                virtualFuelSystem[6][1] = gasProperties_[co2Index_].W() * (gasProperties_[co2Index_].Cp(pi, Ti) - Cpi); // co2
                virtualFuelSystem[6][2] = gasProperties_[h2oIndex_].W() * (gasProperties_[h2oIndex_].Cp(pi, Ti) - Cpi); // h2o
                virtualFuelSystem[6][3] = gasProperties_[o2Index_].W() * (gasProperties_[o2Index_].Cp(pi, Ti) - Cpi); // o2
                virtualFuelSystem[6][4] = gasProperties_[n2Index_].W() * (gasProperties_[n2Index_].Cp(pi, Ti) - Cpi); // n2
                virtualFuelSystem[6][5] = gasProperties_[coIndex_].W() * (gasProperties_[coIndex_].Cp(pi, Ti) - Cpi); // co
                virtualFuelSystem[6][6] = gasProperties_[h2Index_].W() * (gasProperties_[h2Index_].Cp(pi, Ti) - Cpi); // h2

                virtualFuelSystem.source()[0] = Sc;
                virtualFuelSystem.source()[1] = Sh;
                virtualFuelSystem.source()[2] = So;
                virtualFuelSystem.source()[3] = Sn;
                virtualFuelSystem.source()[4] = 1.0; // SumY = 1.0
//                virtualFuelSystem.source()[4] = 0.0; // SumY = 1.0
                virtualFuelSystem.source()[5] = 0;
                virtualFuelSystem.source()[6] = 0;

                scalarField virtualFuelX = virtualFuelSystem.LUsolve();

                scalar virtualFueli = (virtualFuelX[0]);
                scalar virtualCO2i = (virtualFuelX[1]);
                scalar virtualH2Oi = (virtualFuelX[2]);
                scalar virtualO2i = (virtualFuelX[3]);
                scalar virtualN2i = (virtualFuelX[4]);
                scalar virtualCOi = (virtualFuelX[5]);
                scalar virtualH2i = (virtualFuelX[6]);

                scalar totMass =  virtualFueli*gasProperties_[fuelIndex_].W()
                                + virtualCO2i*gasProperties_[co2Index_].W()
                                + virtualH2Oi*gasProperties_[h2oIndex_].W()
                                + virtualO2i*gasProperties_[o2Index_].W()
                                + virtualN2i*gasProperties_[n2Index_].W()
                                + virtualH2i*gasProperties_[h2Index_].W()
                                + virtualCOi*gasProperties_[coIndex_].W() ;


                bvirtualFuelZ[patchi][rifFacei] = virtualFueli*gasProperties_[fuelIndex_].W()/totMass;
                bvirtualCO2Z[patchi][rifFacei] = virtualCO2i*gasProperties_[co2Index_].W()/totMass;
                bvirtualH2OZ[patchi][rifFacei] = virtualH2Oi*gasProperties_[h2oIndex_].W()/totMass;
                bvirtualO2Z[patchi][rifFacei] = virtualO2i*gasProperties_[o2Index_].W()/totMass;
                bvirtualN2Z[patchi][rifFacei] = virtualN2i*gasProperties_[n2Index_].W()/totMass;
                bvirtualCOZ[patchi][rifFacei] = virtualCOi*gasProperties_[coIndex_].W()/totMass;
                bvirtualH2Z[patchi][rifFacei] = virtualH2i*gasProperties_[h2Index_].W()/totMass;

            }
            else
            {

                simpleMatrix<scalar> virtualFuelSystem(6, 0, 0);

                virtualFuelSystem[0][0] = cFuel; // fuel on C
                virtualFuelSystem[0][1] = 0; // h2o on C
                virtualFuelSystem[0][2] = 0; // o2 on O
                virtualFuelSystem[0][3] = 0; // n2 on N
                virtualFuelSystem[0][4] = 1.0; // co on C
                virtualFuelSystem[0][5] = 0.0; // h2 on C

                virtualFuelSystem[1][0] = hFuel; // fuel on H
                virtualFuelSystem[1][1] = 2.0; // h2o on H
                virtualFuelSystem[1][2] = 0.0; // o2 on H
                virtualFuelSystem[1][3] = 0; // n2 on H
                virtualFuelSystem[1][4] = 0.0; // co on H
                virtualFuelSystem[1][5] = 2.0; // h2 on H

                virtualFuelSystem[2][0] = oFuel; // fuel on O
                virtualFuelSystem[2][1] = 1.0; // h2o on O
                virtualFuelSystem[2][2] = 2.0; // o2 on O
                virtualFuelSystem[2][3] = 0.0; // n2 on O
                virtualFuelSystem[2][4] = 1.0; // co on O
                virtualFuelSystem[2][5] = 0.0; // h2 on O

                virtualFuelSystem[3][0] = nFuel; // fuel on N
                virtualFuelSystem[3][1] = 0.0; // h2o on N
                virtualFuelSystem[3][2] = 0.0; // o2 on N
                virtualFuelSystem[3][3] = 2.0; // n2 on N
                virtualFuelSystem[3][4] = 0.0; // co on N
                virtualFuelSystem[3][5] = 0.0; // h2 on N

                virtualFuelSystem[4][0] = 1.0; // fuel on sumY
                virtualFuelSystem[4][1] = 1.0; // h2o on sumY
                virtualFuelSystem[4][2] = 1.0; // o2 on sumY
                virtualFuelSystem[4][3] = 1.0; // n2 on sumY
                virtualFuelSystem[4][4] = 1.0; // co on sumY
                virtualFuelSystem[4][5] = 1.0; // h2 on sumY

                virtualFuelSystem[5][0] = gasProperties_[fuelIndex_].W() * (gasProperties_[fuelIndex_].Ha(pi, Ti) - Hi); // fuel
                virtualFuelSystem[5][1] = gasProperties_[h2oIndex_].W() * (gasProperties_[h2oIndex_].Ha(pi, Ti) - Hi); // h2o
                virtualFuelSystem[5][2] = gasProperties_[o2Index_].W() * (gasProperties_[o2Index_].Ha(pi, Ti) - Hi); // o2
                virtualFuelSystem[5][3] = gasProperties_[n2Index_].W() * (gasProperties_[n2Index_].Ha(pi, Ti) - Hi); // n2
                virtualFuelSystem[5][4] = gasProperties_[coIndex_].W() * (gasProperties_[coIndex_].Ha(pi, Ti) - Hi); // co
                virtualFuelSystem[5][5] = gasProperties_[h2Index_].W() * (gasProperties_[h2Index_].Ha(pi, Ti) - Hi); // co


                virtualFuelSystem.source()[0] = Sc;
                virtualFuelSystem.source()[1] = Sh;
                virtualFuelSystem.source()[2] = So;
                virtualFuelSystem.source()[3] = Sn;
                virtualFuelSystem.source()[4] = 1.0; // SumY = 1.0
                virtualFuelSystem.source()[5] = 0;

                scalarField virtualFuelX = virtualFuelSystem.LUsolve();

                scalar virtualFueli = (virtualFuelX[0]);
                scalar virtualH2Oi = (virtualFuelX[1]);
                scalar virtualO2i = (virtualFuelX[2]);
                scalar virtualN2i = (virtualFuelX[3]);
                scalar virtualCOi = (virtualFuelX[4]);
                scalar virtualH2i = (virtualFuelX[5]);
                scalar virtualCO2i = 0.0;

                scalar totMass =  virtualFueli*gasProperties_[fuelIndex_].W()
                                + virtualCO2i*gasProperties_[co2Index_].W()
                                + virtualH2Oi*gasProperties_[h2oIndex_].W()
                                + virtualO2i*gasProperties_[o2Index_].W()
                                + virtualN2i*gasProperties_[n2Index_].W()
                                + virtualH2i*gasProperties_[h2Index_].W()
                                + virtualCOi*gasProperties_[coIndex_].W() ;


                bvirtualFuelZ[patchi][rifFacei] = virtualFueli*gasProperties_[fuelIndex_].W()/totMass;
                bvirtualCO2Z[patchi][rifFacei] = virtualCO2i*gasProperties_[co2Index_].W()/totMass;
                bvirtualH2OZ[patchi][rifFacei] = virtualH2Oi*gasProperties_[h2oIndex_].W()/totMass;
                bvirtualO2Z[patchi][rifFacei] = virtualO2i*gasProperties_[o2Index_].W()/totMass;
                bvirtualN2Z[patchi][rifFacei] = virtualN2i*gasProperties_[n2Index_].W()/totMass;
                bvirtualCOZ[patchi][rifFacei] = virtualCOi*gasProperties_[coIndex_].W()/totMass;
                bvirtualH2Z[patchi][rifFacei] = virtualH2i*gasProperties_[h2Index_].W()/totMass;

            }

        }

    }

}



// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace surfaceFilmModels
} // End namespace regionModels
} // End namespace Foam

// ************************************************************************* //

