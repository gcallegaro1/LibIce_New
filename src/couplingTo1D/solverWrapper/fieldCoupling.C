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
# include "fieldCoupling.H"


extern "C" int set_hlcmode_
(
    int *objuse,
    char *pname,
    double *tin,
    double *rhouin,
    double *rhoin,
    double *pin,
    double *rhoein
)
{
    wrapper* objects = (wrapper*) objuse;
/*
    Info << "*pname :" << *pname << "------"<< endl;
    Info << "pname :----" << pname<< "------"<< endl;
    Info << "*tin : " << *tin << endl;
    Info << "*rhouin : "  <<*rhouin << endl;
    Info << "*rhoin : " <<*rhoin << endl;
    Info << " *pin : " <<  *pin<< endl;
    Info << " *rhoein : " <<*rhoein << endl;
*/
    objects->solver->setBoundaryValues
    (
        static_cast<Foam::word>(pname),
        static_cast<Foam::scalar>(*rhouin),
        static_cast<Foam::scalar>(*rhoin),
        static_cast<Foam::scalar>(*pin),
        static_cast<Foam::scalar>(*tin)
    );
//    Info << " exit : " <<  *pin<< endl;
    return 1;
}

extern "C" double get_foam_values_
(
    int    *objuse,
    char   *pname,
    char   *fieldName,
    char   *fieldType
)
{
    wrapper *objects = (wrapper *) objuse;

    scalar fieldValue = 0.0;

    const word patchName(pname);
    const word fieldTypeName(fieldType);

    if(fieldTypeName == "scalar")
    {
        fieldValue = objects->solver->getScalarBCValues(pname,fieldName);
    }
    else
    {
        fieldValue = objects->solver->getVectorBCValues(pname,fieldName);
    }

    return(static_cast<double>(fieldValue));
}
