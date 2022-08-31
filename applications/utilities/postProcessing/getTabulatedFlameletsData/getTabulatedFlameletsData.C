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
    dieselFoam

Description
    Solver for diesel spray and combustion.

\*---------------------------------------------------------------------------*/


#include "fvCFD.H"
#include "dynamicFvMesh.H"
#include "momentumTransportModel.H"
#include "multivariateScheme.H"
#include "IFstream.H"
#include "OFstream.H"
#include "Switch.H"
#include "fluidThermophysicalTransportModel.H"
#include "psiReactionThermophysicalTransportModel.H"

#include "RASThermophysicalTransportModel.H"
#include "eddyDiffusivity.H"

#include "basicSprayCloud.H"
#include "psiReactionThermo.H"
#include "SLGThermo.H"
#include "pimpleControl.H"
#include "CorrectPhi.H"
#include "fvOptions.H"
#include "thermoPhysicsTypes.H"

#include "sootModel.H"
#include "fixedTotalEnthalpyFvPatchScalarField.H"
#include "gradientTotalEnthalpyFvPatchScalarField.H"
#include "mixedTotalEnthalpyFvPatchScalarField.H"

#include "fixedTotalUnburntEnthalpyFvPatchScalarField.H"
#include "gradientTotalUnburntEnthalpyFvPatchScalarField.H"
#include "mixedTotalUnburntEnthalpyFvPatchScalarField.H"
#include "progressVariable.H"

#include "getVirtualSpeciesComposition.H"

#include "interpolateXY.H"
#include "flameletCombustionLibrary.H"

#include "scalarDissipationRate.H"

//#include "mixtureFractionVarianceFunctions.H"
#include "computeChiStMean.H"

#include "wallFvPatch.H"
#include "cyclicFvPatch.H"
#include "wedgeFvPatch.H"


#include "AngelbergerWallFunctionFvPatchScalarField.H"
#include "HanReitzWallFunctionFvPatchScalarField.H"
#include "HuhChangWallFunctionFvPatchScalarField.H"

#include "unburnedAngelbergerWallFunctionFvPatchScalarField.H"
#include "unburnedHanReitzWallFunctionFvPatchScalarField.H"
#include "unburnedHuhChangWallFunctionFvPatchScalarField.H"
typedef gasHThermoPhysics gasMixtureProperties;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #define _withSpray
    #define _tabulatedKinetics

    scalar Na = 6.023e+26;
    scalar rhoSoot = 1800.0;

    timeSelector::addOptions();

    #include "postProcess.H"

    #include "setRootCaseLists.H"
    #include "createTime.H"

    instantList timeDirs = timeSelector::select0(runTime, args);
        
    #include "createNamedMesh.H"

    #include "createFields.H"
    #include "createFieldRefs.H"


    #include "readBasicCombustionProperties.H"


    #include "createGasProperties.H"

    #include "createZZ2.H"

    #include "createFlameletLibrary.H"
    #include "createSoot.H"

    #include "createTracers.H"
    #include "createhhu.H"
    #include "createAlphaTu.H"
    #include "createZTracers.H"

    #include "createScalarDissipationRate.H"
    #include "createOutputFields.H"


    #include "readChemistryProperties.H"
    #include "readOutputData.H"
    #include "readWindowData.H"

    bool firstTime = true;

    forAll(timeDirs, timeI)
    {

        runTime.setTime(timeDirs[timeI], timeI);
        Info<< "Time = " << runTime.timeName() << endl;

        #include "createMesh.H"
        #include "createFields.H"
        #include "createZZ2.H"
       
        PtrList<volScalarField> Youtput(flamelets().outputSpecies().size());

        forAll(Youtput, i)
        {
            Youtput.set
            (
                i,
                new volScalarField
                (
                    IOobject
                    (
                        "Youtput"+flamelets().outputSpecies()[i],
                        runTime.timeName(),
                        mesh,
                        IOobject::READ_IF_PRESENT,
                        IOobject::AUTO_WRITE
                    ),
                    mesh,
                    dimensionedScalar("zero", dimless, 0.0),
                    zeroGradientFvPatchScalarField::typeName
                )
            );

        }


        labelList outputSpeciesToGetIndex(0);

        label OHindex = -1;
        label CH2Oindex = -1;

        label cNpIndex = -1;
        label rhosFvIndex = -1;
        label nSpeciesInOutput = 0;
        boolList isChemicalSpecies(0);

        PtrList<gasHThermoPhysics> flameletGasProperties(0);

        //#include "readGravitationalAcceleration.H"

        #include "createTracers.H"
        #include "createhhu.H"
        #include "createAlphaTu.H"
        #include "createZTracers.H"

        const volScalarField& T = thermo.T();

        vector itPosition(parcels.injectors()[0].position(0));
        vector itDirection(parcels.injectors()[0].direction(0));

        Info << "itPosition = " << itPosition << endl;        
        Info << "itDirection = " << itDirection << endl;        
        
        scalarField injDist(rho.size(), 0.0);

        forAll(injDist, celli)
        {
            vector centre = mesh.C()[celli];

            vector distance = centre - itPosition;

            injDist[celli] = distance & itDirection;

        }

        //outputSpeciesToGetIndex.setSize(flamelets().outputSpecies().size(), -1);

/*
        wordList speciesNames(Y.size());
        forAll(speciesNames, kk)
        {
            speciesNames[kk] = Y[kk].name();
        }


        isChemicalSpecies.setSize(outputSpeciesToGet.size(), false);
*/
        nSpeciesInOutput = flamelets().outputSpecies().size();
        
        forAll(outputSpeciesToGet, kk)
        {
            if(outputSpeciesToGet[kk] == "OH")
            {
                OHindex = kk;
            }
            if(outputSpeciesToGet[kk] == "CH2O")
            {
                CH2Oindex = kk;
            }
        }

        if(firstTime)
        {
            firstTime = false;

            flameletGasProperties = gasProperties;

            speciesMass.setSize(nSpeciesInOutput);
            speciesTotMass.setSize(nSpeciesInOutput);
            speciesMol.setSize(nSpeciesInOutput);
            speciesMolDry.setSize(nSpeciesInOutput);

            if(useOpticalWindow)
            {
                speciesMassWindow.setSize(nSpeciesInOutput);
                speciesTotMassWindow.setSize(nSpeciesInOutput);
                speciesMolWindow.setSize(nSpeciesInOutput);
                speciesMolDryWindow.setSize(nSpeciesInOutput);
            }


            mkDir(path+"/averageData/species");

            label curFile = 0;

            forAll(speciesMass, kk)
            {
                speciesMass.set(curFile, new OFstream(path+"/averageData/species/"+outputSpeciesToGet[kk]+".mass"));
                speciesTotMass.set(curFile, new OFstream(path+"/averageData/species/"+outputSpeciesToGet[kk]+".TotMass"));
                speciesMol.set(curFile, new OFstream(path+"/averageData/species/"+outputSpeciesToGet[kk]+".mol"));
                speciesMolDry.set(curFile, new OFstream(path+"/averageData/species/"+outputSpeciesToGet[kk]+".molDry"));
                curFile++;
            }

            if(useOpticalWindow)
            {

                mkDir(path+"/windowData/species");

                label curFile = 0;

                forAll(speciesMass, kk)
                {
                    speciesMassWindow.set(curFile, new OFstream(path+"/windowData/species/"+outputSpeciesToGet[kk]+".mass"));
                    speciesTotMassWindow.set(curFile, new OFstream(path+"/windowData/species/"+outputSpeciesToGet[kk]+".TotMass"));
                    speciesMolWindow.set(curFile, new OFstream(path+"/windowData/species/"+outputSpeciesToGet[kk]+".mol"));
                    speciesMolDryWindow.set(curFile, new OFstream(path+"/windowData/species/"+outputSpeciesToGet[kk]+".molDry"));
                    curFile++;
                }
            }

        }

        #include "writeDataOutput.H"
        #include "writeWindowData.H"

        // soot data
        {

            IOobject cNpHeader
            (
                "cNp",
                mesh.time().timeName(),
                mesh,
                IOobject::MUST_READ
            );

            IOobject rhosFvHeader
            (
                "rhosFv",
                mesh.time().timeName(),
                mesh,
                IOobject::MUST_READ
            );


            if(cNpHeader.typeHeaderOk<volScalarField>(true) && rhosFvHeader.typeHeaderOk<volScalarField>(true))    
            {

                volScalarField rhosFv
                (
                    rhosFvHeader,
                    mesh
                );

                volScalarField cNp
                (
                    cNpHeader,
                    mesh
                );

                volScalarField rhosFvOutput("output-rhosFv", rhosFv);
                rhosFvOutput /= rhoSoot;
                rhosFvOutput.write();

                volScalarField cNpOutput("output-cNp", cNp);
                cNpOutput *= Na;
                cNpOutput.write();

                IOobject sootCFDHeader
                (
                    "soot",
                    runTime.timeName(),
                    mesh,
                    IOobject::MUST_READ
                );

                if (sootCFDHeader.typeHeaderOk<volScalarField>(true))
                {
                    volScalarField sootCFD(sootCFDHeader, mesh);
                    sootMass << runTime.timeName() << "\t" << fvc::domainIntegrate(rho*sootCFD).value() << endl;
                }

                {

                    forAll(sootDiameter, celli)
                    {
                        sootDiameter[celli] = ::pow
                        (
                            max(0.0, rhosFvOutput[celli])
                            /
                            max(cNpOutput[celli], SMALL)
                            ,
                            1.0/3.0
                        );
                    }

                    sootDiameter.correctBoundaryConditions();

                    scalar maxRhosFv = max(rhosFvOutput).value();

                    scalar maxRhosFvPos = GREAT;

                    bool foundRhosFvPos = false;


                    forAll(injDist, celli)
                    {
                        if
                        (
                            rhosFvOutput[celli] > .99 * maxRhosFv
                            &&
                            rhosFvOutput[celli] < 1.01 * maxRhosFv
                            &&
                            maxRhosFv > SMALL
                            &&
                            injDist[celli] < maxRhosFvPos
                        )
                        {
                            foundRhosFvPos = true;
                            maxRhosFvPos = injDist[celli];
                        }
                    }

                    reduce(maxRhosFvPos, minOp<scalar>());

                    reduce(foundRhosFvPos, orOp<bool>());


                    if(foundRhosFvPos)
                    {
                        maxSVF << runTime.timeName() << "\t" << maxRhosFvPos << endl;
                    }

                    scalar sootDiameterAtMaxDist = GREAT;

                    forAll(injDist, celli)
                    {
                        if
                        (
                            injDist[celli] == maxRhosFvPos
                            &&
                            rhosFvOutput[celli] > .99 * maxRhosFv
                            &&
                            rhosFvOutput[celli] < 1.01 * maxRhosFv
                        )
                        {
                            sootDiameterAtMaxDist = sootDiameter[celli];
                        }
                    }

                    reduce(sootDiameterAtMaxDist, minOp<scalar>());

                    maxSPS << runTime.timeName() << "\t" << sootDiameterAtMaxDist << endl;
                    maxFvValue << runTime.timeName() << "\t" << maxRhosFv/rhoSoot << endl;

                }

            }


        }

    }


    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
