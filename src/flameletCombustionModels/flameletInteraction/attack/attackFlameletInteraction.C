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

#include "attackFlameletInteraction.H"
#include "fvMesh.H"
#include "addToRunTimeSelectionTable.H"
#include "autoPtr.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(attackFlameletInteraction, 0);

addToRunTimeSelectionTable
(
    flameletInteractionModel,
    attackFlameletInteraction,
    dictionary
);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

attackFlameletInteraction::attackFlameletInteraction
(
    const dictionary& dict,
    PtrList<autoPtr<flameletCombustionModelType> >& flamelets,
    const PtrList<volScalarField>& Fi,
    const volScalarField& rho,
    const volScalarField& Z,
    const volScalarField& Z2,
    const scalar& stoichiometricMixtureFraction
)
:
    flameletInteractionModel(dict, flamelets, Fi, rho, Z, Z2, stoichiometricMixtureFraction),
    Q_(flamelets.size()),
    tau_(flamelets.size()),
    Cmix_(readScalar(dict.lookup("Cmix"))),
    noInteractionInSameInjection_(dict.lookup("noInteractionInSameInjection")),
    interactEnthalpy_(dict.lookup("interactEnthalpy"))
{
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

attackFlameletInteraction::~attackFlameletInteraction()
{}



void attackFlameletInteraction::computeInteraction
(
    const volScalarField& k,
    const volScalarField& epsilon,
    const volScalarField& mu,
    const labelList& flameletInjectorIndexing
)
{
    label nf = flamelets_.size();
    
    PtrList<scalarField> phii(nf);

    forAll(phii, i)
    {
        phii.set
        (
            i,
            new scalarField(Z_.size(), 0.0)
        );
    }

    forAll(phii, i)
    {
        forAll(phii[i], celli)
        {
//            if(Fi_[i][celli] > (1e-2 * stoichiometricMixtureFraction_))
            if
            (
//                Fi_[i][celli] > (.1 * stoichiometricMixtureFraction_)

                Fi_[i][celli] > (1e-2 * stoichiometricMixtureFraction_)

//                &&
//                Fi_[i][celli] < (10. * stoichiometricMixtureFraction_)
            )
            {
                phii[i][celli] = 1.0;
            }
        }
    }
    scalarField VMesh = Z_.mesh().V();

    for(label i = 0; i < nf; i++)
    {
        for(label j = 0; j < nf; j++)
        {

            tau_[i][j] = 0.0;

            if
            (
                (flameletInjectorIndexing[i] == flameletInjectorIndexing[j])
                &&
                noInteractionInSameInjection_
            )
            {
                Q_[i][j] = 0.0;
            }
            else
            {

                const volScalarField::Internal& Fii = Fi_[i];
                const volScalarField::Internal& rhoi = rho_;
                const volScalarField::Internal& epsiloni = epsilon;
                const volScalarField::Internal& ki = k;


                scalar num = sum(phii[i] * phii[j] * Fii * rhoi * VMesh);

                reduce(num, sumOp<scalar>());

                scalar den = sum(phii[i] * Fii * rhoi * VMesh);

                reduce(den, sumOp<scalar>());

                Q_[i][j] = num/(den+SMALL);

                scalar numTau = sum
                (
                    phii[i] * phii[j] * rhoi * VMesh
                    *
                    epsiloni / ki
                );

                reduce(numTau, sumOp<scalar>());

                scalar denTau = sum(phii[i] * phii[j] * rhoi * VMesh);

                reduce(denTau, sumOp<scalar>());

                tau_[i][j] = Cmix_ * denTau/(numTau+SMALL);
            }
        }
    }

    for(label i = 0; i < nf; i++)
    {
        for(label j = 0; j < nf; j++)
        {
//            if(j != i && flamelets_[i]->isActive(Fi_[i]) && flamelets_[j]->isActive(Fi_[j]))
            if(Q_[i][j] > SMALL && (i != j))
            {
                Info << "Interaction coefficient of flamelet " << i << " with flamelet " << j << " is " << Q_[i][j]
                     << ", turbulent mixing time is " << tau_[i][j] << endl;
            }
        }
    }

    List<PtrList<scalarField> > Ystart(nf);
    forAll(Ystart, i)
    {
        label ns = flamelets_[i]->Y().size();
        Ystart[i].setSize(ns);

        forAll(Ystart[i], j)
        {
            volScalarField::Internal& Yij = flamelets_[i]().Y()[j];
            Ystart[i].set
            (
                j,
                new scalarField(Yij)
            );
        }
    }

    List<scalarField> hStart(nf);
    forAll(hStart, i)
    {
        volScalarField::Internal& hei = flamelets_[i]->thermo().he();
        hStart[i] = hei;
    }

    scalar deltaT = rho_.time().deltaTValue();

    // update species mass fractions
    forAll(flamelets_, ll)
    {
        PtrList<volScalarField>& Yf = flamelets_[ll]->Y();
        forAll(Yf, ns)
        {
            scalarField deltaY(Ystart[ll][ns].size(), 0.0);

            for(label kk = 0; kk < nf; kk++)
            {
                deltaY += Q_[ll][kk]/(tau_[ll][kk]+SMALL) * (Ystart[kk][ns] - Ystart[ll][ns])*deltaT;
                //deltaY += (Ystart[kk][ns] - Ystart[ll][ns]) + (Ystart[ll][ns] - Ystart[kk][ns])*exp(-Q_[ll][kk]/(tau_[ll][kk]+SMALL) * deltaT);


            }
            volScalarField::Internal& Yfi = Yf[ns];
            scalarField& Yfii = Yfi;
            Yfii += deltaY;

        }
    }

    // update enthalpy
    
    

    forAll(flamelets_, ll)
    {
    
        if(interactEnthalpy_)
        {
            volScalarField& hf = flamelets_[ll]->thermo().he();
            
            scalarField deltah(hf.size(), 0.0);

            for(label kk = 0; kk < nf; kk++)
            {
                deltah += Q_[ll][kk]/(tau_[ll][kk]+SMALL) * (hStart[kk] - hStart[ll])*deltaT;
                //deltah += (hStart[kk] - hStart[ll]) + (hStart[ll] - hStart[kk])*exp(-Q_[ll][kk]/(tau_[ll][kk]+SMALL) * deltaT);
            }

            volScalarField::Internal& hfi = hf;
            scalarField& hfii = hf;
            hfii += deltah;

            flamelets_[ll]->thermo().correct();

        }
        

    }

    forAll(flamelets_, ll)
    {
    
        if(!interactEnthalpy_)
        {

            PtrList<volScalarField>& Yf = flamelets_[ll]->Y();
            volScalarField& hf = flamelets_[ll]->thermo().he();

            volScalarField::Internal& hfi = hf;
            scalarField& hfii = hfi;
            
            const volScalarField& Tf = flamelets_[ll]->thermo().T();
            
            forAll(hf, celli)
            {
            
                gasHThermoPhysics mixture = 0.0 * flamelets_[ll]->gasProperties()[0];

                forAll(Yf, ns)
                {
                    mixture += Yf[ns][celli]*flamelets_[ll]->gasProperties()[ns];                        
                }            

                hfii[celli] = mixture.Hs(1e5, Tf[celli]);                

            }

            flamelets_[ll]->thermo().correct();

        }
            
    }

    // correct thermo

}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

