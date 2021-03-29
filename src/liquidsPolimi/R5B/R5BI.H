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

inline Foam::scalar Foam::R5B::rho(scalar p, scalar T) const
{
    return 1.08887E+03+T*(-6.52920E-01+T*5.39705E-09);

//y = 5.39705E-09x2 - 6.52920E-01x + 1.08887E+03    
}


inline Foam::scalar Foam::R5B::pv(scalar p, scalar T) const
{
    return pv_.f(p, T);
}


inline Foam::scalar Foam::R5B::hl(scalar p, scalar T) const
{
    return hl_.f(p, T);
//    return 4.31E+05+T*(-7.90E+02+T*(1.37E+00+T*(1.02E-03+T*(-1.10E-05+T*(1.83E-08+T*(-9.81E-12))))));
}


inline Foam::scalar Foam::R5B::Cp(scalar p, scalar T) const
{
    return Cp_.f(p, T);
}


inline Foam::scalar Foam::R5B::h(scalar p, scalar T) const
{
    return h_.f(p, T);
}


inline Foam::scalar Foam::R5B::Cpg(scalar p, scalar T) const
{
    return Cpg_.f(p, T);
}


inline Foam::scalar Foam::R5B::B(scalar p, scalar T) const
{
    return B_.f(p, T);
}


inline Foam::scalar Foam::R5B::mu(scalar p, scalar T) const
{
    return mu_.f(p, T);
}


inline Foam::scalar Foam::R5B::mug(scalar p, scalar T) const
{
    return mug_.f(p, T);
}


inline Foam::scalar Foam::R5B::kappa(scalar p, scalar T) const
{
    return K_.f(p, T);
}


inline Foam::scalar Foam::R5B::kappag(scalar p, scalar T) const
{
    return Kg_.f(p, T);
}


inline Foam::scalar Foam::R5B::sigma(scalar p, scalar T) const
{
    return sigma_.f(p, T);
}


inline Foam::scalar Foam::R5B::D(scalar p, scalar T) const
{
    return D_.f(p, T);
}


inline Foam::scalar Foam::R5B::D(scalar p, scalar T, scalar Wb) const
{
    return D_.f(p, T, Wb);
}


// ************************************************************************* //
