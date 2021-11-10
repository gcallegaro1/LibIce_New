/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011-2013 OpenFOAM Foundation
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
    equilibriumFlameT

Description
    Calculates the equilibrium flame temperature for a given fuel and
    pressure for a range of unburnt gas temperatures and equivalence
    ratios; the effects of dissociation on O2, H2O and CO2 are included.

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "Time.H"
#include "dictionary.H"
#include "IFstream.H"
#include "OFstream.H"
#include "Ostream.H"
#include "OSspecific.H"
#include "IOmanip.H"
#include "Random.H"
#include "mathematicalConstants.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::validArgs.append("controlFile");
    argList args(argc, argv);

    const fileName controlFileName = args[1];

    // Construct control dictionary
    IFstream controlFile(controlFileName);

    // Check controlFile stream is OK
    if (!controlFile.good())
    {
        FatalErrorIn(args.executable())
            << "Cannot read file " << controlFileName
            << abort(FatalError);
    }

    dictionary control(controlFile);

    vector direction(control.lookup("direction")); 
    direction /= mag(direction);
    
    scalar coneAngle(readScalar(control.lookup("angle"))); 
    
    label nTest(readLabel(control.lookup("nTest")));
    label nStats(readLabel(control.lookup("nStats")));

    Random rndGen(label(0));
    scalar magV = 0.0;
    vector tangent;

    while (magV < SMALL)
    {
        vector testThis = rndGen.sample01<vector>();

        tangent = testThis - (testThis & direction)*direction;
        magV = mag(tangent);
    }

    vector tgDir1 = tangent/magV;
    vector tgDir2  = direction ^ tgDir1;
    
    Info << "direction = " << direction << ", mag = " << mag(direction) << endl;
    Info << "tgDir1 = " << tgDir1 << ", mag = " << mag(tgDir1) << endl;
    Info << "tgDir2 = " << tgDir2 << ", mag = " << mag(tgDir2) << endl;
    
    scalarField angleStatistics(nStats);
    labelList nAnglesInIntervals(nStats, 0);
    
    forAll(angleStatistics, agi)
    {
        angleStatistics[agi] = coneAngle*agi/angleStatistics.size()/2.0;
    }
    
    Info << "angleStatistics = " << angleStatistics << endl;
    
    for(label nt = 0; nt < nTest; nt++)
    {


/*
        scalar angle = rndGen.sample01<scalar>()*coneAngle*constant::mathematical::pi/360.0;
    
        scalar alpha = ::sin(angle);
        scalar dcorr = ::cos(angle);

        scalar beta = 2.0*constant::mathematical::pi*rndGen.sample01<scalar>();

        // randomly distributed vector normal to the injection vector
        vector normal = vector::zero;
        
        normal = alpha*
        (
            tgDir1*::cos(beta) +
            tgDir2*::sin(beta)
        );
        
        // set the direction of injection by adding the normal vector
        vector dir = dcorr*direction + normal;
        dir /= mag(dir);
        
        scalar dirz = (dir.z());
                
        scalar dirxy = ::sqrt
                        (
                            ::sqr((dir.x()))
                            +
                            ::sqr((dir.y()))
                        );                            

        //Info << "dirx = " << dir.x() << ", diry = " << dir.y() << ", dirz = " << dir.z() << endl;

        Info <<  dir.x() << "," << dir.y() << "," << dir.z() << endl;
                                     
        scalar tanTheta = mag(dirxy/dirz);  
        
        scalar curTheta = ::atan(tanTheta);
        
        //Info << "curTheta = " << 180.0*curTheta/constant::mathematical::pi << endl;
        
        scalar curThetaDeg = 180.0*curTheta/constant::mathematical::pi;
*/        

        scalar theta = vGreat;
        vector tanVec = vector::max;

        const scalar beta = 2*constant::mathematical::pi*rndGen.scalar01();
        const scalar frac = rndGen.scalar01();
        const vector n = normalised(direction);

        Info << "direction = " << direction << endl;       
        Info << "n = " << n << endl;
        Info << "perpendicular(n) = " << perpendicular(n) << endl;
        
        const vector t1 = normalised(perpendicular(n));        
        Info << "t1 = " << t1 << endl;
        
        const vector t2 = normalised(n ^ t1);
        Info << "t2 = " << t2 << endl;

        tanVec = t1*::cos(beta) + t2*::sin(beta);
        theta =
                ::sqrt
                (
                    frac*::sqr(coneAngle)
                );
                
        theta = constant::mathematical::pi/180.0*theta;         
                        
        // The direction of injection
        const vector dirVec =
            normalised
            (
                ::cos(theta)*normalised(direction)
              + ::sin(theta)*tanVec
            );

        Info <<  dirVec.x() << "," << dirVec.y() << "," << dirVec.z() << endl;
        
        
    }
        
    Info <<  nAnglesInIntervals << endl;
    

    Info<< nl << "end" << endl;

    return 0;
}


// ************************************************************************* //
