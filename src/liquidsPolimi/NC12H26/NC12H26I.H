/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2018 OpenFOAM Foundation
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

inline Foam::scalar Foam::NC12H26::rho(scalar p, scalar T) const
{
    return rho_.f(p, T);
}


inline Foam::scalar Foam::NC12H26::pv(scalar p, scalar T) const
{
    return pv_.f(p, T);
}


inline Foam::scalar Foam::NC12H26::hl(scalar p, scalar T) const
{
    return hl_.f(p, T);
}


inline Foam::scalar Foam::NC12H26::Cp(scalar p, scalar T) const
{

    scalar cl = 6.48462534E-09*pow(T, 5.0)
                - 1.40680345E-05*pow(T, 4.0)
                + 1.19932368E-02*pow(T, 3.0)
                - 5.01609165E+00*pow(T, 2.0)
                + 1.03220987E+03*pow(T, 1.0)
                - 8.15781819E+04;


    return cl;

}


inline Foam::scalar Foam::NC12H26::h(scalar p, scalar T) const
{
    scalar h =  4.467525604E-11*pow(T, 5.0)
                - 9.682369936E-08*pow(T, 4.0)
                + 8.321894051E-05*pow(T, 3.0)
                - 3.339505275E-02*pow(T, 2.0)
                + 8.437207531E+00*pow(T, 1.0)
                - 1.585116289E+03;

//    Info << "h = " << h << endl;

    return h*1000.0;

}


inline Foam::scalar Foam::NC12H26::Cpg(scalar p, scalar T) const
{
    return Cpg_.f(p, T);
}


inline Foam::scalar Foam::NC12H26::B(scalar p, scalar T) const
{
    return B_.f(p, T);
}


inline Foam::scalar Foam::NC12H26::mu(scalar p, scalar T) const
{
    return mu_.f(p, T);
}


inline Foam::scalar Foam::NC12H26::mug(scalar p, scalar T) const
{
    return mug_.f(p, T);
}


inline Foam::scalar Foam::NC12H26::kappa(scalar p, scalar T) const
{
    return kappa_.f(p, T);
}


inline Foam::scalar Foam::NC12H26::kappag(scalar p, scalar T) const
{
    return kappag_.f(p, T);
}


inline Foam::scalar Foam::NC12H26::sigma(scalar p, scalar T) const
{
    return sigma_.f(p, T);
}


inline Foam::scalar Foam::NC12H26::D(scalar p, scalar T) const
{
    return D_.f(p, T);
    

/*

    scalar sigma1 = 7.22;
    scalar sigma2 = 3.711;

    scalar eps1 = 522.;
    scalar eps2 = 78.6;

    scalar sigma12 = .5*(sigma1 + sigma2);
    scalar epsT = sqrt(eps1*eps2)/T;

    epsT = 1.0/epsT;

    scalar omega = 2.662;
    if(epsT <= 1.85 && epsT > 0.3)
    {
        omega = pow(1.464931E+00*epsT,-4.853196E-01  );
    }
    else if(epsT <= 9 && epsT > 1.85)
    {
        omega = pow(1.243125E+00*epsT,-2.390930E-01 );
    }
    else if(epsT > 9)
    {
        omega = pow(1.064804E+00*epsT,-1.572644E-01  );
    }

    scalar pRatio = p/101325.0;

    scalar Diff = 1.86e-3 * pow(T, 1.5) * pow((1.0/ 170. + 1.0/28.8), .5)/(pRatio * sqr(sigma12) * omega);

    return Diff*1e-4;
*/    
}


inline Foam::scalar Foam::NC12H26::D(scalar p, scalar T, scalar Wb) const
{
    return D_.f(p, T, Wb);
}


// ************************************************************************* //
