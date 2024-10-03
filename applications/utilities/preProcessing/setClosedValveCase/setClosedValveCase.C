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
#include "wallFvPatch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{

    timeSelector::addOptions();

    argList::addBoolOption
    (
        "initialize",
        "displays only the commands but does not run them"
    );

    argList::validOptions.insert("O2", "Initial O2 Mass Fractions");
    argList::validOptions.insert("H2O", "Initial H2O Mass Fractions");
    argList::validOptions.insert("CO2", "Initial CO2 Mass Fractions");

    argList::validOptions.insert("TPiston", "Piston temperature");
    argList::validOptions.insert("TLiner", "Liner temperature");
    argList::validOptions.insert("TCylinderHead", "Cylinder Head Temperature");

    argList::validOptions.insert("otherSpecies", "list of other species for composition initialization");
    argList::validOptions.insert("otherSpeciesMassFractions", "mass fractions of other species for composition initialization");

    argList::validOptions.insert("otherBoundaries", "list of other boundaries for temperature initialization");
    argList::validOptions.insert("otherBoundaryTemperatures", "list of other boundary temperatures");

    argList::validOptions.insert("p0IVC", "pressure at IVC time");
    argList::validOptions.insert("T0IVC", "Initial H2O Mass Fractions");

    argList::validOptions.insert("heatTransferModel", "Name of the heat transfer boundary condition");


#   include "setRootCase.H"
#   include "createTime.H"
#   include "createMesh.H"

    const bool initializeCase = args.optionFound("initialize");

    if(initializeCase)
    {
        
        Info << "initialize case" << endl;
        
        scalar initO2 = readScalar(IStringStream(args.options()["O2"])());
        scalar initCO2 = readScalar(IStringStream(args.options()["CO2"])());
        scalar initH2O = readScalar(IStringStream(args.options()["H2O"])());
                
        volScalarField O2
        (
            IOobject
            (
                "O2",
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar("zero", dimless, initO2),
            zeroGradientFvPatchScalarField::typeName
        );
        
        volScalarField::Internal&  O2i = O2;
        scalarField& iO2 = O2i;
        iO2 = initO2;
        
        Info << "max O2 = " << max(O2) << ", initO2 = " << initO2 <<  endl;        
        
        O2.write();

        volScalarField CO2
        (
            IOobject
            (
                "CO2",
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar("zero", dimless, initCO2),
            zeroGradientFvPatchScalarField::typeName
        );

        volScalarField::Internal&  CO2i = CO2;
        scalarField& iCO2 = CO2i;
        iCO2 = initCO2;

        CO2.write();

        Info << "max CO2 = " << max(CO2) << ", initCO2 = " << initCO2 <<  endl;        

        volScalarField H2O
        (
            IOobject
            (
                "H2O",
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar("zero", dimless, initH2O),
            zeroGradientFvPatchScalarField::typeName
        );

        volScalarField::Internal&  H2Oi = H2O;
        scalarField& iH2O = H2Oi;
        iH2O = initH2O;

        H2O.write();

        Info << "max H2O = " << max(H2O) << ", initH2O = " << initH2O <<  endl;        

        scalarField otherSpeciesMassFractions(0);

        if(args.optionFound("otherSpecies"))
        {

            wordList otherSpeciesNames(IStringStream(args.options()["otherSpecies"])());
            otherSpeciesMassFractions = scalarField(IStringStream(args.options()["otherSpeciesMassFractions"])());

            PtrList<volScalarField> otherSpeciesY(otherSpeciesNames.size());
            forAll(otherSpeciesY, os)
            {
                otherSpeciesY.set
                (
                    os,
                    new volScalarField
                    (
                        IOobject
                        (
                            otherSpeciesNames[os],
                            runTime.timeName(),
                            mesh,
                            IOobject::READ_IF_PRESENT,
                            IOobject::NO_WRITE
                        ),
                        mesh,
                        dimensionedScalar("zero", dimless, otherSpeciesMassFractions[os]),
                        zeroGradientFvPatchScalarField::typeName
                    )
                );

                volScalarField::Internal&  Yii = otherSpeciesY[os];
                scalarField& iYi = Yii;
                iYi =  otherSpeciesMassFractions[os];

                otherSpeciesY[os].write();
                
            }
        }

        scalar initN2 = 1.0 - initO2 - initCO2 - initH2O - sum(otherSpeciesMassFractions);

        volScalarField N2
        (
            IOobject
            (
                "N2",
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar("zero", dimless, initN2),
            zeroGradientFvPatchScalarField::typeName
        );

        volScalarField::Internal&  N2i = N2;
        scalarField& iN2 = N2i;
        iN2 = initN2;

        N2.write();

        Info << "max N2 = " << max(N2) << ", initN2 = " << initN2 <<  endl;        

        scalar initp = readScalar(IStringStream(args.options()["p0IVC"])());
        

        volScalarField p
        (
            IOobject
            (
                "p",
                runTime.timeName(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            ),
            mesh
        );

        volScalarField::Internal& pIf = p;
        scalarField& pVals = pIf;

        pVals = initp;
        p.correctBoundaryConditions();
        p.write();

        scalar initT = readScalar(IStringStream(args.options()["T0IVC"])());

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

        volScalarField::Internal& TIf = T;
        scalarField& tVals = TIf;

        tVals = initT;

        label pistonIndex = mesh.boundaryMesh().findPatchID("piston");
        label linerIndex = mesh.boundaryMesh().findPatchID("liner");
        label cylinderHeadIndex = mesh.boundaryMesh().findPatchID("cylinderHead");
        
        if(pistonIndex < 0)
        {
            WarningIn("Patch called piston") << "not found" << endl;
        }
        else
        {
            scalar tPiston = readScalar(IStringStream(args.options()["TPiston"])());
            T.boundaryFieldRef()[pistonIndex] == tPiston;        
        }

        if(linerIndex < 0)
        {
            WarningIn("Patch called liner") << "not found" << endl;
        }
        else
        {
            scalar tLiner = readScalar(IStringStream(args.options()["TLiner"])());
            T.boundaryFieldRef()[linerIndex] == tLiner;
        }


        if(cylinderHeadIndex < 0)
        {
            WarningIn("Patch called cylinderHead") << "not found" << endl;
        }
        else
        {
            scalar tCylinderHead = readScalar(IStringStream(args.options()["TCylinderHead"])());
            T.boundaryFieldRef()[cylinderHeadIndex] == tCylinderHead;
        }      

        if(args.optionFound("otherBoundaries"))
        {
            wordList otherBoundaries(IStringStream(args.options()["otherBoundaries"])());
            scalarField otherBoundaryTemperatures = scalarField(IStringStream(args.options()["otherBoundaryTemperatures"])());

            forAll(otherBoundaries, obi)
            {
                if(mesh.boundaryMesh().findPatchID(otherBoundaries[obi]) < 0)
                {
                    FatalError << "Patch called " << otherBoundaries[obi] << " not found" << abort(FatalError);
                }
                else
                {
                    label boundaryIndex = mesh.boundaryMesh().findPatchID(otherBoundaries[obi]);
                    T.boundaryFieldRef()[boundaryIndex] == otherBoundaryTemperatures[obi];
                }
            }

        }

        T.correctBoundaryConditions();

        T.write();

    }

    if(args.optionFound("heatTransferModel"))
    {
        word heatTransferModelType = IStringStream(args.options()["heatTransferModel"])();
        heatTransferModelType += "WallFunction";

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

        wordList alphatBoundaryTypes(T.boundaryField().size());

        const volScalarField::Boundary& tbf = T.boundaryField();

        alphatBoundaryTypes = tbf.types();

        forAll(mesh.boundary(), patchi)
        {
            if(typeid(mesh.boundary()[patchi]) == typeid(wallFvPatch))
            {
                alphatBoundaryTypes[patchi] = heatTransferModelType;
            }
        }

        volScalarField alphat
        (
            IOobject
            (
                "alphat",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar("zero", dimensionSet(1, -1, -1, 0, 0, 0, 0), 0.0),
            alphatBoundaryTypes
        );

        alphat.write();

    }

    Info<< "\n end\n";

    return 0;
}


// ************************************************************************* //
