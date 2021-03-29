/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM; if not, write to the Free Software Foundation,
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

\*---------------------------------------------------------------------------*/

#include "GalmicheLFS.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


inline scalar GalmicheLFS::SuRef
(
    scalar phi
) const
{

    if(uniformEqvr_)
    {
        phi = uniformEqvrValue_;
    }

    if (phi > SMALL)
    {
//        return W_*pow(phi, eta_)*exp(-xi_*sqr(phi - 1.075));
        return
        (
            A_
            +
            B_*(phi-phim_)
            +
            C_*pow(phi-phim_, 2.0)
            +
            D_*pow(phi-phim_, 3.0)
            +
            E_*pow(phi-phim_, 4.0)
        );
    }
    else
    {
        return 0.0;
    }
}


inline scalar GalmicheLFS::Su0pTphi
(
    scalar p,
    scalar Tu,
    scalar phi,
    scalar Yres
) const
{

    static const scalar Tref = 423.0;
    static const scalar pRef = 1.013e5;

    scalar alphas = alpha1_ + alpha2_ * (phi - phim_);
    scalar betas = beta1_ + beta2_ * (phi - phim_);
    scalar gammas = gamma1_ + gamma2_ * (phi - phim_);

    return 1e-2*SuRef(phi)*pow((Tu/Tref), alphas)*pow((p/pRef), betas)*(1 - f_*Yres);

}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
