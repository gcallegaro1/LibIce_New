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
#include "liquidMixtureProperties.H"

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


    autoPtr<liquidMixtureProperties> fuels
    (
        liquidMixtureProperties::New
        (
            control.subDict("liquids")
        )
    );
    
    scalar Tmin = readScalar(control.lookup("Tmin"));
    scalarField xFuels(1, 1.0);

    Info << "fuel critical temperature is " << fuels->Tc(xFuels); 

    scalar Tmax = fuels->Tc(xFuels);
    if(control.found("Tmax"))
    {
        Tmax = readScalar(control.lookup("Tmax"));
    }
    
    label nTSteps = 100;
    
    if(control.found("nTSteps"))
    {
        nTSteps = readLabel(control.lookup("nTSteps"));
    }
    
    scalar delta = (Tmax - Tmin)/nTSteps;

    fileName path = args.rootPath()+"/"+args.globalCaseName();
    
//    OFstream liquidFile(path+"/liquidProperties.dat");
    OFstream liquidFile(path+"/"+fuels->components()[0]+".dat");
    
    for(label i = 0; i < nTSteps + 1; i++)
    {
        scalar curT = Tmin+scalar(i)*delta;
        
//        Info << "curT = " << curT << endl;
       
        
        liquidFile 
        << curT                                                 //1
        << "\t" << fuels->pv(1e5,curT,xFuels)/1e5               //2
        << "\t" << fuels->rho(1e5,curT,xFuels)                  //3
        << "\t" << 1.0/fuels->rho(1e5,curT,xFuels)              //4
        << "\t" << fuels->properties()[0].h(1e5,curT)/1000.0    //5
        << "\t" << fuels->Cp(1e5,curT,xFuels)/1e3               //6
        << "\t" << fuels->mu(1e5,curT,xFuels)                   //7
        << "\t" << fuels->kappa(1e5,curT,xFuels)                    //8
        << "\t" << fuels->sigma(1e5,curT,xFuels)                //9
        << "\t" << (fuels->hl(1e5,curT,xFuels))/1000.0          //10
        << "\t" << fuels->properties()[0].D(1e5,curT)           //11
        << "\t" << fuels->properties()[0].kappag(1e5,curT)  //12
        << "\t" << fuels->properties()[0].Cpg(1e5,curT)  //13
        << "\t" << fuels->properties()[0].mug(1e5,curT) // 14
        //<< "\t" << fuels->properties()[0].B(1e5,curT)   // 15
        << endl;
    }

    Info<< nl << "end" << endl;

    return 0;
}


// ************************************************************************* //
