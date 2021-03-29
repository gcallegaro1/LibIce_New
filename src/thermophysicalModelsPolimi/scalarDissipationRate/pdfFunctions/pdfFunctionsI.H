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

#include "pdfFunctions.H"

namespace Foam
{

    inline double fastPow(double a, double b)
    {
        int e = (int) b;
        union
        {
            double d;
            int x[2];
        }

        u = { a };
        u.x[1] = (int)((b - e) * (u.x[1] - 1072632447) + 1072632447);
        u.x[0] = 0;

  // exponentiation by squaring with the exponent's integer part
  // double r = u.d makes everything much slower, not sure why
        double r = 1.0;
        while (e)
        {
            if (e & 1)
            {
                r *= a;
            }
            a *= a;
            e >>= 1;
        }

        return r * u.d;
    }

    inline scalar fastPdf
    (
        scalar alphaCalc,
        scalar betaCalc,
        scalar z
    )
    {
        if(z > SMALL && z < 1-SMALL && alphaCalc > 0 && betaCalc > 0)
        {
            return fastPow(z, alphaCalc - 1.0) * fastPow((1.0 - z), betaCalc - 1.0);
        }
        else
        {
            return 0;
        }
    }


}
