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

inline Foam::scalar Foam::sazhinDiesel::rho(scalar p, scalar T) const
{
    scalar rhoL = 840.0 / (1.0 + 0.00067*(T-288.0));

    return rhoL;
}


inline Foam::scalar Foam::sazhinDiesel::pv(scalar p, scalar T) const
{

    scalar pVap = 0.0;
    
    if(T < 380.0)
    {
        pVap = 1000.0 * exp(8.5872101 - 2591/(T - 43.0));
    }
    else if(T >= 380.0 && T < 500.0)
    {
        pVap = 1000.0 * exp(14.060729 - 4436.099/(T - 43.0));
    }
    else if(T >= 500.0 && T < 620.0)
    {
        pVap = 1000.0 * exp(12.93692 - 3922.5184/(T - 43.0)) ;   
    }
    else
    {
        pVap = 1000.0 * exp(16.209535 - 5810.817/(T - 43.0)) ;       
    }
    
    return pVap;

//    return pv_.f(p, T);
}


inline Foam::scalar Foam::sazhinDiesel::hl(scalar p, scalar T) const
{
/*
    scalar hLat =   -1.13628344E-07*pow(T, 5.0)
                    + 2.40168697E-04*pow(T, 4.0)
                    - 2.03038901E-01*pow(T, 3.0)
                    + 8.54226816E+01*pow(T, 2.0)
                    - 1.83553413E+04*pow(T, 1.0)
                    + 1.99113526E+06;

    return hLat*1000.0;
*/

    return hl_.f(p, T);
}


inline Foam::scalar Foam::sazhinDiesel::Cp(scalar p, scalar T) const
{
    
    scalar cl = 264 + 6.33*T - 0.00296*sqr(T);

    return cl;
}


inline Foam::scalar Foam::sazhinDiesel::h(scalar p, scalar T) const
{
    scalar h =  4.467525604E-11*pow(T, 5.0)
                - 9.682369936E-08*pow(T, 4.0)
                + 8.321894051E-05*pow(T, 3.0)
                - 3.339505275E-02*pow(T, 2.0)
                + 8.437207531E+00*pow(T, 1.0)
                - 1.585116289E+03;

//    Info << "h = " << h << endl;

    return h*1000.0;

//    return h_.f(p, T);
}


inline Foam::scalar Foam::sazhinDiesel::Cpg(scalar p, scalar T) const
{
    return Cpg_.f(p, T);
}


inline Foam::scalar Foam::sazhinDiesel::B(scalar p, scalar T) const
{
    return B_.f(p, T);
}


inline Foam::scalar Foam::sazhinDiesel::mu(scalar p, scalar T) const
{
    return mu_.f(p, T);
}


inline Foam::scalar Foam::sazhinDiesel::mug(scalar p, scalar T) const
{
    return mug_.f(p, T);
}


inline Foam::scalar Foam::sazhinDiesel::kappa(scalar p, scalar T) const
{
    return K_.f(p, T);
}


inline Foam::scalar Foam::sazhinDiesel::kappag(scalar p, scalar T) const
{
    return Kg_.f(p, T);
}


inline Foam::scalar Foam::sazhinDiesel::sigma(scalar p, scalar T) const
{
//    scalar sL = 0.0528 * (1.0 - T/659.);
//    return sL;
    return sigma_.f(p, T);
}


inline Foam::scalar Foam::sazhinDiesel::D(scalar p, scalar T) const
{


    
   return D_.f(p, T);

//    Info << "D_.f(p, T) = " << D_.f(p, T) << endl;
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

/*
    Info << "sigma12 = " << sigma12 << ", epsT = " << epsT << ", omega = " << omega << ", T = " << T << ", p = " << p << endl;

    Info << "diff = " << Diff*1e-4 << endl;
*/

    return Diff*1e-4;

}


inline Foam::scalar Foam::sazhinDiesel::D(scalar p, scalar T, scalar Wb) const
{
    return D_.f(p, T, Wb);
}


// ************************************************************************* //
