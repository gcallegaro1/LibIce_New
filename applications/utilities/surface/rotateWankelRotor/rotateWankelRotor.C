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

Application
    surfaceTransformPoints

Description
    Transform (scale/rotate) a surface.
    Like transformPoints but for surfaces.

    The rollPitchYaw option takes three angles (degrees):
    - roll (rotation about x) followed by
    - pitch (rotation about y) followed by
    - yaw (rotation about z)

    The yawPitchRoll does yaw followed by pitch followed by roll.

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "OFstream.H"
#include "IFstream.H"
#include "boundBox.H"
#include "transformField.H"
#include "Pair.H"
#include "quaternion.H"
#include "mathematicalConstants.H"

#include "MeshedSurfaces.H"

using namespace Foam;
using namespace Foam::constant::mathematical;


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{

    argList::addOption
    (
        "offset",
        "scalar",
        "angular offset with respect to the reference rotor. Usual values are 0, 360, 720"
    );


    #include "removeCaseOptions.H"

    argList::noParallel();
    argList::validArgs.append("surface file");
    argList::validArgs.append("output surface file");

    argList::validOptions.insert("eccentricity", "rotor eccentricity");
    argList::validOptions.insert("angle", "Rotation angle");

    argList args(argc, argv);

    scalar thetaOffset = args.optionLookupOrDefault("offset", 0.0);

    thetaOffset = thetaOffset*constant::mathematical::pi/180.0;


    const fileName surfFileName = args[1];
    const fileName outFileName  = args[2];
    

    Info<< "Reading surf from " << surfFileName << " ..." << nl
        << "Writing surf to " << outFileName << " ..." << endl;


    if (args.options().empty())
    {
        FatalErrorInFunction
            << "No options supplied, please use one or more of "
               "-translate, -rotate or -scale options."
            << exit(FatalError);
    }

    const scalar ecc = readScalar(IStringStream(args.options()["eccentricity"])());
    const scalar angle = readScalar(IStringStream(args.options()["angle"])())*constant::mathematical::pi/180.0;

    meshedSurface surf1(surfFileName);

    pointField points(surf1.points());
    
    forAll(points, pointi)
    {
        scalar px = points[pointi].x();
        scalar pz = points[pointi].z();
        scalar R = ::sqrt(::sqr(px) + ::sqr(pz));
        
        //scalar npx = ecc*::cos(3.0*angle)+R*::cos(angle);
        //scalar npz = ecc*::sin(3.0*angle)+R*::sin(angle);
        
        //Info << "ecc = " << ecc << ", cos3 = " << ::cos(3.0*angle) << ", R = " << R << ", cos = " << ::cos(angle) << endl;
        //Info << "ecc = " << ecc << ", sin3 = " << ::cos(3.0*angle) << ", R = " << R << ", cos = " << ::sin(angle) << endl;

        //scalar npx = px;
        //scalar npz = pz;
        
        //Info << "old p = " <<  points[pointi] << ", new p = " << npx << ", " <<  points[pointi].y() << ", " << npz << endl;

        //scalar npx=-ecc*::cos(3.0*angle)+px*::cos(angle)+pz*::sin(angle);       
        //scalar npz=ecc*::sin(3.0*angle)-px*::sin(angle)+pz*::cos(angle);       

        scalar npx=-ecc*::cos(angle+thetaOffset)+px*::cos((angle+thetaOffset)/3.0)+pz*::sin((angle+thetaOffset)/3.0);       
        scalar npz=ecc*::sin(angle+thetaOffset)-px*::sin((angle+thetaOffset)/3.0)+pz*::cos((angle+thetaOffset)/3.0);       

        points[pointi].x() = npx;
        points[pointi].z() = npz;                                
                        
    }


    surf1.movePoints(points);
    surf1.write(outFileName);

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
