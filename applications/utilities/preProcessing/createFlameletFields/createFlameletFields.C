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

Application
    engineSwirl

Description
    Generates a swirling flow for engine calulations

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "IFstream.H"
#include "zeroGradientFvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{

    timeSelector::addOptions();

    argList::addBoolOption
    (
        "dualFuel",
        "initialize dualFuel data"
    );


#   include "setRootCase.H"
#   include "createTime.H"

    const bool dualFuel  = args.optionFound("dualFuel");
    
    // Get times list
    instantList timeDirs = timeSelector::select0(runTime, args);

    runTime.setTime(timeDirs[0], 0);

    IFstream controlFile(args.globalCaseName()/"flameletSetup");
    dictionary flameletControlDict(controlFile);

    label nFlamelets = readLabel(flameletControlDict.lookup("nFlamelets"));
    labelList nFlameletsPerInjector = flameletControlDict.lookup("nFlameletsPerInjector");

#   include "createMesh.H"

    IOdictionary chemistryProperties
    (
        IOobject
        (
            "chemistryProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    
    if(!Pstream::parRun())
    {
        chemistryProperties.remove("nFlamelets");
        chemistryProperties.add("nFlamelets", nFlamelets);

        chemistryProperties.remove("nFlameletsPerInjector");
//        chemistryProperties.add("nFlameletsPerInjector", nFlameletsPerInjector);
        chemistryProperties.remove("nFlameletsFuel2");

        chemistryProperties.regIOobject::write();


        string flameletsPerInjector;
        flameletsPerInjector += "nFlameletsPerInjector ";
        flameletsPerInjector += "(";
        for(label kk = 0; kk < nFlameletsPerInjector.size(); kk++)
        {
            flameletsPerInjector += Foam::name(nFlameletsPerInjector[kk]);
            flameletsPerInjector += " ";
        }
        flameletsPerInjector += ");";

        Info << flameletsPerInjector << endl;

        string command = "sed -i '/nFlamelets/ a " + flameletsPerInjector + " ' " + args.path() + "/constant/chemistryProperties";
        Info << "Command 1 = " << command << endl;
        system(command);
        
        if(dualFuel)
        {
            
            label nGasFlamelets = readLabel(flameletControlDict.lookup("nGasFlamelets"));
            string nFlameletsFuel2 =  "nFlameletsFuel2 " + Foam::name(nGasFlamelets) + ";";
            string command = "sed -i '/nFlameletsPerInjector/ a " + nFlameletsFuel2 + " ' " + args.path() + "/constant/chemistryProperties";
            
            system(command);
        }

    }

    Info << "Creating Z field" << endl;

    volScalarField Z
    (
        IOobject
        (
            "Z",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    Z.write();

    Info << "Creating Z2 field" << endl;

    volScalarField Z2
    (
        IOobject
        (
            "Z2",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    Z2.write();
    
    if(dualFuel)
    {
    
        volScalarField ZFuel2
        (
            IOobject
            (
                "ZFuel2",
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar("zero", dimless, 0.0),
            zeroGradientFvPatchScalarField::typeName
        );

        ZFuel2.write();
    
    }

    Info << "Creating Chi field" << endl;

    volScalarField Chi
    (
        IOobject
        (
            "Chi",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    Chi.write();

    Info << "Creating I field" << endl;

    volScalarField I
    (
        IOobject
        (
            "I",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    I.write();

    Info << "Creating Ydefault field" << endl;

    volScalarField Ydefault
    (
        IOobject
        (
            "Ydefault",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    Ydefault.write();

    Info << "Creating Zsat field" << endl;

    volScalarField Zsat
    (
        IOobject
        (
            "Zsat",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    Zsat.write();


    volScalarField T
    (
        IOobject
        (
            "T",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        ),
        mesh
    );

    Info << "Creating Tu field" << endl;
    volScalarField Tu
    (
        IOobject
        (
            "Tu",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        T
    );

    Tu.write();

    Info << "Creating soot fields" << endl;

    volScalarField soot
    (
        IOobject
        (
            "soot",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    soot.write();

    volScalarField rhosFv
    (
        IOobject
        (
            "rhosFv",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimMass/dimLength/dimLength/dimLength, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    rhosFv.write();

    volScalarField cNp
    (
        IOobject
        (
            "cNp",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimMoles/dimLength/dimLength/dimLength, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    cNp.write();

    Info<< "\n end\n";

    return 0;
}


// ************************************************************************* //
