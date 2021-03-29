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

#include "attackMicromixingFlameletInteraction.H"
#include "fvMesh.H"
#include "addToRunTimeSelectionTable.H"
#include "autoPtr.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(attackMicromixingFlameletInteraction, 0);

addToRunTimeSelectionTable
(
    flameletInteractionModel,
    attackMicromixingFlameletInteraction,
    dictionary
);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

attackMicromixingFlameletInteraction::attackMicromixingFlameletInteraction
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
    Cmix_(readScalar(dict.lookup("Cmix")))

{
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

attackMicromixingFlameletInteraction::~attackMicromixingFlameletInteraction()
{}



void attackMicromixingFlameletInteraction::computeInteraction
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
            if
            (
                Fi_[i][celli] > (1e-2 * stoichiometricMixtureFraction_)
            )
            {
                phii[i][celli] = 1.0;
            }
        }
    }
    scalarField VMesh = Z_.mesh().V();

    scalarField nu = mu.internalField() / rho_.internalField();

    scalarField microMixingRate = pow(epsilon.internalField() / nu, 0.5);

    for(label i = 0; i < nf; i++)
    {

        const volScalarField::Internal& Fii = Fi_[i];
        const volScalarField::Internal& rhoi = rho_;
        const volScalarField::Internal& epsiloni = epsilon;
        const volScalarField::Internal& ki = k;

        for(label j = 0; j < nf; j++)
        {
            scalar num = sum(phii[i] * phii[j] * Fii * rhoi * VMesh);
            scalar den = sum(phii[i] * Fii * rhoi * VMesh);
            Q_[i][j] = num/(den+SMALL);

            scalar numTau = sum
            (
                phii[i] * phii[j] * Fii * rhoi * VMesh
                *
                microMixingRate
            );

            tau_[i][j] = Cmix_ * den/(numTau+SMALL);

            if(j != i && flamelets_[i]->isActive(Fi_[i]) && flamelets_[j]->isActive(Fi_[j]))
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
            Ystart[i].set
            (
                j,
                new scalarField(flamelets_[i]().Y()[j].internalField())
            );
        }
    }

    List<scalarField> hStart(nf);
    forAll(hStart, i)
    {
        volScalarField::Internal& hei = flamelets_[i]->thermo().he();
        scalarField& heif = hei;
        hStart[i] = heif;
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
            }

            volScalarField::Internal& Yfi = Yf[ns];
            scalarField& Yfii = Yfi;
            Yfii += deltaY;

        }
    }

    // update enthalpy

    forAll(flamelets_, ll)
    {
        volScalarField& hf = flamelets_[ll]->thermo().he();

        scalarField deltah(hf.size(), 0.0);

        for(label kk = 0; kk < nf; kk++)
        {
            deltah += Q_[ll][kk]/(tau_[ll][kk]+SMALL) * (hStart[kk] - hStart[ll])*deltaT;
        }

        volScalarField::Internal& hfi = hf;
        scalarField& hfii = hf;
        hfii += deltah;

        flamelets_[ll]->thermo().correct();

    }


    // correct thermo

}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
