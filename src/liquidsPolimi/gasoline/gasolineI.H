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

inline Foam::scalar Foam::gasoline::rho(scalar p, scalar T) const
{
    return rho_.f(p, T);
}


inline Foam::scalar Foam::gasoline::pv(scalar p, scalar T) const
{

    scalar pVap = 0.0;

    if(T < 300.0)
    {
//      pv = 0.0000005983683*A2^4 - 0.0005296426*A2^3 + 0.177016*A2^2 - 26.42435*A2 + 1484.13
        pVap = T*(T*(T*(0.0005983683*T - 0.5296426) + 0.177016e3 ) - 26.42435e3) + 1484.13e3;
    }
    else if(T >= 300 && T < 400.0)
    {
//      pv = 0.000001188811*A12^4 - 0.001381507*A12^3 + 0.6330886*A12^2 - 134.1008*A12 + 10958.85
        pVap = T*(T*(T*(0.001188811*T - 1.381507) + 0.6330886e3 ) - 134.1008e3) + 10958.85e3;
    }
    else if(T >= 400 && T < 500.0)
    {
//      pv = -0.000008741259*A22^4 + 0.01573038*A22^3 - 10.4081*A22^2 + 3026.216*A22 - 327527.9
        pVap = T*(T*(T*(-0.008741259*T + 0.01573038e3) - 10.4081e3 ) + 3026.216e3) - 327527.9e3;
    }
    else
    {
//        pv = 0.0001458333*A32^4 - 0.306713*A32^3 + 241.9896*A32^2 - 84820.13*A32 + 11140733
        pVap = T*(T*(T*(0.1458333*T - 0.306713e3) + 241.9896e3 ) - 84820.13e3) + 11140733e3;
    }

    return pVap;
}


inline Foam::scalar Foam::gasoline::hl(scalar p, scalar T) const
{
    return hl_.f(p, T);
}


inline Foam::scalar Foam::gasoline::Cp(scalar p, scalar T) const
{
    return Cp_.f(p, T);
}


inline Foam::scalar Foam::gasoline::h(scalar p, scalar T) const
{
    return h_.f(p, T);
}


inline Foam::scalar Foam::gasoline::Cpg(scalar p, scalar T) const
{
    return Cpg_.f(p, T);
}


inline Foam::scalar Foam::gasoline::B(scalar p, scalar T) const
{
    return B_.f(p, T);
}


inline Foam::scalar Foam::gasoline::mu(scalar p, scalar T) const
{
    return mu_.f(p, T);
}


inline Foam::scalar Foam::gasoline::mug(scalar p, scalar T) const
{
    return mug_.f(p, T);
}


inline Foam::scalar Foam::gasoline::kappa(scalar p, scalar T) const
{
    return K_.f(p, T);
}


inline Foam::scalar Foam::gasoline::kappag(scalar p, scalar T) const
{
    return Kg_.f(p, T);
}


inline Foam::scalar Foam::gasoline::sigma(scalar p, scalar T) const
{
    return sigma_.f(p, T);
}


inline Foam::scalar Foam::gasoline::D(scalar p, scalar T) const
{
    return D_.f(p, T);
}


inline Foam::scalar Foam::gasoline::D(scalar p, scalar T, scalar Wb) const
{
    return D_.f(p, T, Wb);
}


// ************************************************************************* //
