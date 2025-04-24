/* -----------------------------------------------------------------------------
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 1991-2005 OpenCFD Ltd.
     \\/     M anipulation  |
--------------------------------------------------------------------------------
License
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
    Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307 USA

----------------------------------------------------------------------------- */
# include "appObjects.H"
# include "timeCoupling.H"


extern "C" int set_foamtime_ss_
(
    int *objuse, 
    double *deltaTime1
)
{
    wrapper *objects = (wrapper *) objuse;
    
    objects-> solver->setTimeStep(static_cast<Foam::scalar>(*deltaTime1));

    return 1;
}

extern "C" double get_ctime_(int *objwrap, double *conum1d)
{
    wrapper* objects = (wrapper*) objwrap;

    return(objects->solver->dtMin(static_cast<Foam::scalar>(*conum1d)));
}

