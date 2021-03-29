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

#include "TRIF.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace regionModels
{
namespace flameletCombustionModels
{

void TRIF::updateHHu()
{

    volScalarField& hs = thermo_.he();

    volScalarField& Tthermo =  const_cast<volScalarField&>
        (regionMesh().lookupObject<volScalarField>("T"));

    scalarField TfromH(h_.size());
    scalarField TfromHsFirst(h_.size());
    forAll(TfromH, celli)
    {
        gasHThermoPhysics mixture = 0.0 * gasProperties_[0];
        forAll(Y_, ns)
        {
            mixture += Y_[ns][celli]/ gasProperties_[ns].W() * gasProperties_[ns];
        }

        TfromH[celli] = mixture.THa(h_[celli], p_[celli], 1000.0);
        Tthermo[celli] = TfromH[celli];
        hs[celli] = mixture.Hs(p_[celli], TfromH[celli]);
        TfromHsFirst[celli] = mixture.THs(hs[celli], p_[celli], TfromH[celli]);

    }

    forAll(h_.boundaryField(), patchi)
    {
        fvPatchScalarField& ph = h_.boundaryFieldRef()[patchi];
        const fvPatchScalarField& pT = T_.boundaryField()[patchi];
        const fvPatchScalarField& pP = p_.boundaryField()[patchi];
        if (pT.fixesValue())
        {
            forAll(pT, facei)
            {

                gasHThermoPhysics mixture = 0.0 * gasProperties_[0];
                forAll(Y_, ns)
                {
                    mixture += Y_[ns].boundaryField()[patchi][facei] / gasProperties_[ns].W() * gasProperties_[ns];
                }

                ph[facei] = mixture.Ha(pP[facei], pT[facei]);

            }
        }
    }

    h_.correctBoundaryConditions();

    volScalarField::Boundary& bhs = hs.boundaryFieldRef();

    forAll(hs.boundaryField(), patchi)
    {
        forAll(hs.boundaryField()[patchi], facei)
        {
            bhs[patchi][facei] = h_.boundaryField()[patchi][facei];
        }
    }

    forAll(hs.boundaryField(), patchi)
    {
        forAll(hs.boundaryField()[patchi], facei)
        {
            forAll(Y_, ns)
            {
                bhs[patchi][facei] -= Y_[ns].boundaryField()[patchi][facei] * gasProperties_[ns].Hf();
            }
        }
    }

    hs.correctBoundaryConditions();

    thermo_.correct();

    forAll(Tu_, celli)
    {
        gasHThermoPhysics mixture = 0.0 * gasProperties_[0];

        scalarField Yunb(Y_.size());
        forAll(Yunb, kk)
        {
            Yunb[kk] = Ytracers_[kk][celli];
        }

        forAll(Yunb, ns)
        {
            mixture += Yunb[ns]/gasProperties_[ns].W()*gasProperties_[ns];
        }

        Tu_[celli] = mixture.THa(hu_[celli], p_[celli], Tu_[celli]);
        hu_[celli] = mixture.Ha(p_[celli], Tu_[celli]);

    }

    Tu_.correctBoundaryConditions();

    forAll(hu_.boundaryField(), patchi)
    {
        fvPatchScalarField& phu = hu_.boundaryFieldRef()[patchi];
        fvPatchScalarField& pTu = Tu_.boundaryFieldRef()[patchi];
        const fvPatchScalarField& pP = p_.boundaryField()[patchi];

        if (pTu.fixesValue())
        {
            forAll(pTu, facei)
            {

                gasHThermoPhysics mixture = 0.0 * gasProperties_[0];
                forAll(Ytracers_, ns)
                {
                    mixture += Ytracers_[ns].boundaryField()[patchi][facei] / gasProperties_[ns].W() * gasProperties_[ns];
                }

                phu[facei] = mixture.Ha(pP[facei], pTu[facei]);

            }
        }
        else
        {
            forAll(pTu, facei)
            {

                gasHThermoPhysics mixture = 0.0 * gasProperties_[0];
                forAll(Ytracers_, ns)
                {
                    mixture += Ytracers_[ns].boundaryField()[patchi][facei] / gasProperties_[ns].W() * gasProperties_[ns];
                }

                pTu[facei] = mixture.THa(phu[facei], pP[facei], pTu[facei]);

            }
        }
    }

    hu_.correctBoundaryConditions();

    forAll(rhou_, celli)
    {
        gasHThermoPhysics mixture = 0.0 * gasProperties_[0];

        scalarField Yunb(Y_.size());
        forAll(Yunb, kk)
        {
            Yunb[kk] = Ytracers_[kk][celli];
        }

        forAll(Yunb, ns)
        {
            mixture += Yunb[ns]/gasProperties_[ns].W()*gasProperties_[ns];
        }

        rhou_[celli] = mixture.rho(p_[celli], Tu_[celli]);

    }

    volScalarField::Boundary& brhou = rhou_.boundaryFieldRef();

    forAll(rhou_.boundaryField(), patchi)
    {

        forAll(rhou_.boundaryField()[patchi], facei)
        {

            gasHThermoPhysics mixture = 0.0 * gasProperties_[0];

            scalarField Yunb(Y_.size());
            forAll(Yunb, kk)
            {
                Yunb[kk] = Ytracers_[kk].boundaryField()[patchi][facei];
            }

            forAll(Yunb, ns)
            {
                mixture += Yunb[ns]/gasProperties_[ns].W()*gasProperties_[ns];
            }

            brhou[patchi][facei] = mixture.rho(p_.boundaryField()[patchi][facei], Tu_.boundaryField()[patchi][facei]);

        }

    }

    rhou_.correctBoundaryConditions();



}

void TRIF::computeRhou()
{

    forAll(rhou_, celli)
    {
        gasHThermoPhysics mixture = 0.0 * gasProperties_[0];

        scalarField Yunb(Y_.size());
        forAll(Yunb, kk)
        {
            Yunb[kk] = Ytracers_[kk][celli];
        }

        forAll(Yunb, ns)
        {
            mixture += Yunb[ns]/gasProperties_[ns].W()*gasProperties_[ns];
        }

        rhou_[celli] = mixture.rho(p_[celli], Tu_[celli]);

    }

    volScalarField::Boundary& brhou = rhou_.boundaryFieldRef();

    forAll(rhou_.boundaryField(), patchi)
    {

        forAll(rhou_.boundaryField()[patchi], facei)
        {

            gasHThermoPhysics mixture = 0.0 * gasProperties_[0];

            scalarField Yunb(Y_.size());
            forAll(Yunb, kk)
            {
                Yunb[kk] = Ytracers_[kk].boundaryField()[patchi][facei];
            }

            forAll(Yunb, ns)
            {
                mixture += Yunb[ns]/gasProperties_[ns].W()*gasProperties_[ns];
            }

            brhou[patchi][facei] = mixture.rho(p_.boundaryField()[patchi][facei], Tu_.boundaryField()[patchi][facei]);

        }

    }

    rhou_.correctBoundaryConditions();

}

}
}
}
