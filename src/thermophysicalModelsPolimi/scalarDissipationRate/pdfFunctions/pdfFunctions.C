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

Namespace
    Foam::scalarDissipationRate

Description
    Namespace for scalar dissipation rate models


Class
    Foam::scalarDissipationRate

Description
    Abstract class for computation of scalar dissipation rate for the RIF combustion model

SourceFiles
    scalarDissipationRate.C
    scalarDissipationRateNew.C

\*---------------------------------------------------------------------------*/

#include "pdfFunctions.H"

namespace Foam
{

scalar gammaFunction(const scalar x)
{
    label i,k,m;
    scalar ga,gr,r,z;

    static scalar g[] = {
        1.0,
        0.5772156649015329,
       -0.6558780715202538,
       -0.420026350340952e-1,
        0.1665386113822915,
       -0.421977345555443e-1,
       -0.9621971527877e-2,
        0.7218943246663e-2,
       -0.11651675918591e-2,
       -0.2152416741149e-3,
        0.1280502823882e-3,
       -0.201348547807e-4,
       -0.12504934821e-5,
        0.1133027232e-5,
       -0.2056338417e-6,
        0.6116095e-8,
        0.50020075e-8,
       -0.11812746e-8,
        0.1043427e-9,
        0.77823e-11,
       -0.36968e-11,
        0.51e-12,
       -0.206e-13,
       -0.54e-14,
        0.14e-14};

    if (x > 171.0) return 1e308;    // This value is an overflow flag.
    if (x == (int)x) {
        if (x > 0.0) {
            ga = 1.0;               // use factorial
            for (i=2;i<x;i++) {
               ga *= i;
            }
         }
         else
            ga = 1e308;
     }
     else {
        if (fabs(x) > 1.0) {
            z = fabs(x);
            m = (int)z;
            r = 1.0;
            for (k=1;k<=m;k++) {
                r *= (z-k);
            }
            z -= m;
        }
        else
            z = x;
        gr = g[24];
        for (k=23;k>=0;k--) {
            gr = gr*z+g[k];
        }
        ga = 1.0/(gr*z);
        if (fabs(x) > 1.0) {
            ga *= r;
            if (x < 0.0) {
                ga = -M_PI/(x*ga*sin(M_PI*x));
            }
        }
    }
    return ga;
}


scalar erfcinv(const scalar x)
{

    scalar y = 1 - x;
    if(y < (-1+SMALL))
    {
        return -GREAT;
    }
    if(y > 1-SMALL)
    {
        return GREAT;
    }
    return erfinv(y);

}

scalar erfinv(const Foam::scalar x)
{

    scalar  Y,A,B,X,Z,W,WI,SN,SD,F,Z2,SIGMA;

    scalar  A1=-.5751703,A2=-1.896513,A3=-.5496261E-1;
    scalar  B0=-.1137730,B1=-3.293474,B2=-2.374996,B3=-1.187515;
    scalar  C0=-.1146666,C1=-.1314774,C2=-.2368201,C3=.5073975e-1;
    scalar  D0=-44.27977,D1=21.98546,D2=-7.586103;
    scalar  E0=-.5668422E-1,E1=.3937021,E2=-.3166501,E3=.6208963E-1;
    scalar  F0=-6.266786,F1=4.666263,F2=-2.962883;
    scalar  G0=.1851159E-3,G1=-.2028152E-2,G2=-.1498384,G3=.1078639E-1;
    scalar  H0=.9952975E-1,H1=.5211733,H2=-.6888301E-1;
    //  scalar  RINFM=1.7014E+38;

    X=x;
    SIGMA=sign(X);
//    it_error_if(X<-1 || X>1,"erfinv : argument out of bounds");
    Z=::fabs(X);
    if (Z>.85) {
    A=1-Z;
    B=Z;
    W=::sqrt(-log(A+A*B));
    if (W>=2.5) {
        if (W>=4.) {
        WI=1./W;
        SN=((G3*WI+G2)*WI+G1)*WI;
        SD=((WI+H2)*WI+H1)*WI+H0;
        F=W+W*(G0+SN/SD);
        } else {
        SN=((E3*W+E2)*W+E1)*W;
        SD=((W+F2)*W+F1)*W+F0;
        F=W+W*(E0+SN/SD);
        }
    } else {
        SN=((C3*W+C2)*W+C1)*W;
        SD=((W+D2)*W+D1)*W+D0;
        F=W+W*(C0+SN/SD);
    }
    } else {
    Z2=Z*Z;
    F=Z+Z*(B0+A1*Z2/(B1+Z2+A2/(B2+Z2+A3/(B3+Z2))));
    }
    Y=SIGMA*F;
    return Y;
}

scalar pdf
(
    scalar alphaCalc,
    scalar betaCalc,
    scalar z
)
{
    
//    scalar alphaCalc = alpha; 
//    scalar betaCalc = beta; 
    
    /*
    scalar fMax = 1.0 / (1.0 + (betaCalc - 1.0)/(alphaCalc - 1.0));

    scalar maxValue = 1000;

    if(alpha > maxValue)
    {
        alphaCalc = 500;
        betaCalc = ((alphaCalc - 1.0) - fMax * (alphaCalc - 2.0))/fMax;
    }

    if(beta > maxValue)
    {
        betaCalc = 500;
        alphaCalc = (1.0 + fMax * (betaCalc - 2.0))/(1.0 - fMax);
    }
    */


    //return pow(max(z,SMALL), alpha - 1.0) * pow(max((1.0 - z),SMALL), beta - 1.0);
    
    //Info << "z = " << z << ", alphaCalc = " << alphaCalc << ", betaCalc = " << betaCalc << endl;

    if(z > SMALL && z < 1-SMALL && alphaCalc > 0 && betaCalc > 0)
    {
        return pow(z, alphaCalc - 1.0) * pow((1.0 - z), betaCalc - 1.0);
    }
    else
    {
        return 0;
    }
}


scalar pdf
(
    scalar gammaNum,
    scalar gammaDen,
    scalar alpha,
    scalar beta,
    scalar z
)
{
    if(z > SMALL && z < 1-SMALL && alpha > 0 && beta > 0)
    {
        return gammaNum/gammaDen * pow(z, alpha - 1.0) * pow((1.0 - z), beta - 1.0);
    }
    else
    {
        return 0;
    }
}




scalar Beta1
(
    scalar Z,
    scalar Z2
)
{
    scalar b1 = Z
                *
                (
                    Z * (1.0 - Z) / max(Z2, SMALL)
                    -
                    1.0
                );

    return b1;
}

scalar Beta2
(
    scalar Z,
    scalar Z2
)
{
    scalar b2 = (1.0 - Z) * (Z * (1.0 - Z)/max(Z2,SMALL) - 1.0);

    return b2;
}

//Returns the value ln[??(xx)] for xx > 0.
scalar gammln(scalar xx)
{
    scalar x,y; //tmp,ser;

/*
    static scalar cof[6]=
    {
        76.18009172947146,
        -86.50532032941677,
        24.01409824083091,
        -1.231739572450155,
        0.1208650973866179e-2,
        -0.5395239384953e-5
    };
*/

    register label j;

    y=x=xx;
    scalar tmp=x+5.5;
    tmp -= (x+0.5)*log(max(SMALL,tmp));
    scalar ser=1.000000000190015;

    for (j=0;j<=5;j++) ser += cof_[j]/++y;
    
    return -tmp+log(max(SMALL,2.5066282746310005*ser/x));
}

//Returns the value of the beta function B(z;w).
scalar Beta(scalar alpha, scalar beta)
{
    
    scalar alphaCalc = alpha; 
    scalar betaCalc = beta; 
    
    scalar fMax = 1.0 / (1.0 + (betaCalc - 1.0)/(alphaCalc - 1.0));

    scalar maxValue = 500;

    if(alpha > maxValue)
    {
        alphaCalc = 500;
        betaCalc = ((alphaCalc - 1.0) - fMax * (alphaCalc - 2.0))/fMax;
    }

    if(beta > maxValue)
    {
        betaCalc = 500;
        alphaCalc = (1.0 + fMax * (betaCalc - 2.0))/(1.0 - fMax);
    }
    
    return exp(gammln(alphaCalc)+gammln(betaCalc)-gammln(alphaCalc+betaCalc));

}


}
