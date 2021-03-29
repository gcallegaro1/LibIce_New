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

#include "DAdamoLFS.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


inline scalar DAdamoLFS::SuRef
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
        
        scalar logphi = log(max(0.6, min(1.6,phi))); 

        scalar su0 = ((((a_[5]*logphi+a_[4])*logphi + a_[3])*logphi + a_[2])*logphi + a_[1])*logphi + a_[0];
        
        if(phi >= 0.6 && phi <= 1.6)
        {                    
            return su0;
        }
        else if(phi < 0.6)
        {
            scalar corr = max(0,(l_[1]*mag(phi - 0.6)+l_[0])/l_[0]);
            return su0*corr;
        }
        else
        {
            scalar corr = (r_[2]*sqr(min(2.5, phi) - 1.6)+r_[1]*mag(min(2.5, phi)-1.6)+r_[0])/r_[0];
            return su0*corr;
        }    
                        
    }
    else
    {
        return 0.0;
    }

}


inline scalar DAdamoLFS::Su0pTphi
(
    scalar p,
    scalar Tu,
    scalar phi,
    scalar Yres
) const
{

    static const scalar Tref = 825.0;
    static const scalar pRef = 7e6;

    scalar logphi = log(max(0.6, min(1.6,phi))); 
    scalar b = ((((b_[5]*logphi+b_[4])*logphi + b_[3])*logphi + b_[2])*logphi + b_[1])*logphi + b_[0];
    scalar c = ((((c_[5]*logphi+c_[4])*logphi + c_[3])*logphi + c_[2])*logphi + c_[1])*logphi + c_[0];

    scalar blend = 1.0;        

    if(phi < 0.6)
    {
        blend = 1.0 + m2_ * (p - pRef)/pRef * mag(phi - 0.6)/0.1;
    }
    if(phi > 1.6)
    {
        blend = 1.0 + m1_ * (p - pRef)/pRef * mag(max(2.5,phi) - 1.6)/0.9;
    }    
    
    return 1e-2*SuRef(phi)*pow((Tu/Tref), b)*pow((p/pRef), c)*(1 - f_*Yres)*blend;

}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
