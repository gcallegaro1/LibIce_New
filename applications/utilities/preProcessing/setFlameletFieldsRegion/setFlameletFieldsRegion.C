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

#include "interpolateXY.H"
#include "flameletCombustionLibrary.H"

#include "scalarDissipationRate.H"

#include "BasicChemistryModel.H"
#include "chemistrySolver.H"

#include "flameletCombustionModel.H"

#include "computeChiStMean.H"

#include "wallFvPatch.H"
#include "cyclicFvPatch.H"
#include "wedgeFvPatch.H"

#include "AngelbergerWallFunctionFvPatchScalarField.H"
#include "HanReitzWallFunctionFvPatchScalarField.H"
#include "HuhChangWallFunctionFvPatchScalarField.H"
#include "flameletInteractionModel.H"

typedef gasHThermoPhysics gasMixtureProperties;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{

    #define _withSpray

    argList::addOption
    (
        "singleFlamelet",
        "label",
        "initialize only a single flamelet"
    );

    argList::addBoolOption
    (
        "dualFuel",
        "initialize dualFuel data"
    );

    #include "postProcess.H"

    #include "setRootCaseLists.H"


    Switch allFlamelets(true);

    label flameletToInialize = -1;
    if (args.optionFound("singleFlamelet"))
    {

        flameletToInialize = (args.optionLookupOrDefault("singleFlamelet", -1));

        Info<< "Only flamelet" << flameletToInialize << " will be initialized" << endl;
        allFlamelets = false;
    }

    const bool dualFuel  = args.optionFound("dualFuel");



    #include "createTime.H"
    #include "createDynamicFvMesh.H"
    #include "createDyMControls.H"

    #include "createFields.H"

    #include "initContinuityErrs.H"
    #include "createRhoUfIfPresent.H"

    #include "readBasicCombustionProperties.H"

    #include "readFlameletCombustionProperties.H"

    #include "readChemistryProperties.H"
    #include "createZZ2Chi.H"

    IOdictionary tableGenDict
    (
        IOobject
        (
            "chemistryTableProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    autoPtr<flameletCombustionLibrary> fLibrary
    (
        flameletCombustionLibrary::New
        (
            tableGenDict,
            runTime
        )
    );


    if(allFlamelets)
    {
        #include "createFlamelets.H"

        Info << "Creating " << nFlamelets << " flamelets" << endl;

        for(label nf = 0; nf < nFlamelets; nf++)
        {

            // initializing flamelet fields at startTime

            const PtrList<volScalarField>& YRIF(flamelets[nf]().Y());

            scalarField compositionInAir(flamelets[nf]().Y().size(), 0);

            scalarField avgCompositionsInAir(speciesInAir.size());

            label fuelIndexRIF = -1;
            label o2IndexRIF = -1;

            label fuelIndexCFD = -1;
            label o2IndexCFD = -1;

            label o2InAirIndex = -1;
            label fuelIndexInAir = -1;

            scalar avgP = p.weightedAverage(mesh.V()).value();

            labelList airLabelsCFD(speciesInAir.size(), -1);
            labelList airLabelsRIF(speciesInAir.size(), -1);

            forAll(speciesInAir, i)
            {

                forAll(YRIF, j)
                {

                    if(speciesInAir[i] == YRIF[j].name())
                    {
                        airLabelsRIF[i] = j;
                    }

                    if(YRIF[j].name() == fuelName)
                    {
                        fuelIndexRIF = j;
                    }

                    if(YRIF[j].name() == "O2")
                    {
                        o2IndexRIF = j;
                    }

                }

                if(speciesInAir[i] == "O2")
                {
                    o2InAirIndex = i;
                }

                if(speciesInAir[i] == fuelName)
                {
                    fuelIndexInAir = i;
                }

            }

            forAll(speciesInAir, i)
            {
                forAll(Y, j)
                {

                    if(speciesInAir[i] == Y[j].name())
                    {
                        airLabelsCFD[i] = j;
                    }

                    if(Y[j].name() == fuelName)
                    {
                        fuelIndexCFD = j;
                    }

                    if(Y[j].name() == "O2")
                    {
                        o2IndexCFD = j;
                    }

                }
            }

            forAll(Y, i)
            {
                forAll(speciesInAir, j)
                {

                    if(Y[i].name() == speciesInAir[j])
                    {
                        avgCompositionsInAir[j] = fvc::domainIntegrate(rho * Y[i]).value()/fvc::domainIntegrate(rho).value();
                    }

                }
            }

            scalar fuelStoich = 1.0;
            scalar o2Stoich = stoichiometricMassAirFuelRatio / (1.0 + .766/.233);

            scalarField otherSpeciesInAir(speciesInAir.size());

            forAll(otherSpeciesInAir, j)
            {
                if(j != o2InAirIndex)
                {
                    otherSpeciesInAir[j] = avgCompositionsInAir[j]/avgCompositionsInAir[o2InAirIndex]*o2Stoich;
                }
            }

            otherSpeciesInAir[o2InAirIndex] = o2Stoich;

            scalar stoichMixtureFraction = fuelStoich / (1.0 + sum(otherSpeciesInAir));

            if(fuelIndexInAir > -1)
            {
                Info << "Premixed fuel found" << endl;
                stoichMixtureFraction =  fuelStoich / (1.0 + sum(otherSpeciesInAir) - otherSpeciesInAir[fuelIndexInAir]);
            }

            forAll(airLabelsRIF, j)
            {
                label airIndex = airLabelsRIF[j];
                compositionInAir[airIndex] = avgCompositionsInAir[j];
            }

            scalar avgEnthalpy = fvc::domainIntegrate(rho * (hs)).value()/fvc::domainIntegrate(rho).value();

            gasHThermoPhysics mixture = 0.0 * gasProperties[0];

            forAll(airLabelsCFD, i)
            {
                label airIndex = airLabelsCFD[i];
                //mixture += avgCompositionsInAir[i]/gasProperties[airIndex].W() * gasProperties[airIndex];
                mixture += avgCompositionsInAir[i] * gasProperties[airIndex];
            }

            scalar airT = mixture.THs(avgEnthalpy, avgP, 500.0);

            Info << "Boundary conditions" << endl;
            Info << "{" << endl;

            Info << "\n    Z = " << 0 << ";\n" <<  endl;
            Info << "    T = " << airT << ";" << endl;

            label kk = 0;

            forAll(speciesInAir, i)
            {
                Info << "    " << speciesInAir[i] << " = " << avgCompositionsInAir[i] << ";" << endl;
            }
            Info << "}" << endl;


            Info << "{" << endl;
            Info << "\n    Z = 1;\n\n    T = " << Tfuel << ";" << endl;
            Info << "}" << endl;

            Info << "Fuel index RIF = " << fuelIndexRIF << ", fuel index CFD = " << fuelIndexCFD << endl;

    //        Info << "air composition = " << compositionInAir << endl;

            scalar fuelHv = 0.0;

            if(includeFuelEvaporation)
            {
                fuelHv = parcels.composition().liquids().properties()[0].hl(1e5, Tfuel);
            }

            Info << "Fuel latent heat of evaporation is: " << fuelHv << endl;


            flamelets[nf]().initialize
            (
                compositionInAir,
                fuelIndexRIF,
                airT,
                Tfuel,
                fuelHv
            );

            Info << "Stoichiometric mixture fraction is " << stoichMixtureFraction << endl;
            
            if(!dualFuel)
            {
                combustionProperties.remove("stoichiometricMixtureFraction");
                combustionProperties.add("stoichiometricMixtureFraction", stoichMixtureFraction);
            }
            else
            {
                combustionProperties.remove("stoichiometricMixtureFractionFuel2");
                combustionProperties.add("stoichiometricMixtureFractionFuel2", stoichMixtureFraction);
            }
        }


        combustionProperties.regIOobject::write();
    }
    else
    {

        typedef regionModels::flameletCombustionModels::flameletCombustionModel flameletCombustionModelType;

        PtrList<autoPtr<flameletCombustionModelType> > flamelets(1);

        {

            Info << "*********************************************" << endl;
            Info << "Creating flamelet " << flameletToInialize << endl;


            flamelets.set
            (
                0,
                new autoPtr<flameletCombustionModelType>
                (
                    flameletCombustionModelType::New
                    (
                        mesh,
                        p.weightedAverage(mesh.V()).value(),
                        0.0,
                        flameletToInialize,
                        sdr[flameletToInialize],
                        fLibrary
                    )
                )
            );

            Info << "Created flamelet " << flameletToInialize << endl;
            Info << "*********************************************" << endl;
        }


        {

            // initializing flamelet fields at startTime

            const PtrList<volScalarField>& YRIF(flamelets[0]().Y());

            scalarField compositionInAir(flamelets[0]().Y().size(), 0);

            scalarField avgCompositionsInAir(speciesInAir.size());

            label fuelIndexRIF = -1;
            label o2IndexRIF = -1;

            label fuelIndexCFD = -1;
            label o2IndexCFD = -1;

            label o2InAirIndex = -1;
            label fuelIndexInAir = -1;

            scalar avgP = p.weightedAverage(mesh.V()).value();

            labelList airLabelsCFD(speciesInAir.size(), -1);
            labelList airLabelsRIF(speciesInAir.size(), -1);

            forAll(speciesInAir, i)
            {

                forAll(YRIF, j)
                {

                    if(speciesInAir[i] == YRIF[j].name())
                    {
                        airLabelsRIF[i] = j;
                    }

                    if(YRIF[j].name() == fuelName)
                    {
                        fuelIndexRIF = j;
                    }

                    if(YRIF[j].name() == "O2")
                    {
                        o2IndexRIF = j;
                    }

                }

                if(speciesInAir[i] == "O2")
                {
                    o2InAirIndex = i;
                }

                if(speciesInAir[i] == fuelName)
                {
                    fuelIndexInAir = i;
                }

            }

            forAll(speciesInAir, i)
            {
                forAll(Y, j)
                {

                    if(speciesInAir[i] == Y[j].name())
                    {
                        airLabelsCFD[i] = j;
                    }

                    if(Y[j].name() == fuelName)
                    {
                        fuelIndexCFD = j;
                    }

                    if(Y[j].name() == "O2")
                    {
                        o2IndexCFD = j;
                    }

                }
            }

            forAll(Y, i)
            {
                forAll(speciesInAir, j)
                {

                    if(Y[i].name() == speciesInAir[j])
                    {
                        avgCompositionsInAir[j] = fvc::domainIntegrate(rho * Y[i]).value()/fvc::domainIntegrate(rho).value();
                    }

                }
            }

            scalar fuelStoich = 1.0;
            scalar o2Stoich = stoichiometricMassAirFuelRatio / (1.0 + .766/.233);

            scalarField otherSpeciesInAir(speciesInAir.size());

            forAll(otherSpeciesInAir, j)
            {
                if(j != o2InAirIndex)
                {
                    otherSpeciesInAir[j] = avgCompositionsInAir[j]/avgCompositionsInAir[o2InAirIndex]*o2Stoich;
                }
            }

            otherSpeciesInAir[o2InAirIndex] = o2Stoich;

            scalar stoichMixtureFraction = fuelStoich / (1.0 + sum(otherSpeciesInAir));

            if(fuelIndexInAir > -1)
            {
                Info << "Premixed fuel found" << endl;
                stoichMixtureFraction =  fuelStoich / (1.0 + sum(otherSpeciesInAir) - otherSpeciesInAir[fuelIndexInAir]);
            }

            forAll(airLabelsRIF, j)
            {
                label airIndex = airLabelsRIF[j];
                compositionInAir[airIndex] = avgCompositionsInAir[j];
            }

            scalar avgEnthalpy = fvc::domainIntegrate(rho * (hs)).value()/fvc::domainIntegrate(rho).value();

            gasHThermoPhysics mixture = 0.0 * gasProperties[0];

            forAll(airLabelsCFD, i)
            {
                label airIndex = airLabelsCFD[i];
                //mixture += avgCompositionsInAir[i]/gasProperties[airIndex].W() * gasProperties[airIndex];
                mixture += avgCompositionsInAir[i] * gasProperties[airIndex];
            }

            scalar airT = mixture.THs(avgEnthalpy, avgP, 500.0);

            Info << "Boundary conditions" << endl;
            Info << "{" << endl;

            Info << "\n    Z = " << 0 << ";\n" <<  endl;
            Info << "    T = " << airT << ";" << endl;

            label kk = 0;

            forAll(speciesInAir, i)
            {
                Info << "    " << speciesInAir[i] << " = " << avgCompositionsInAir[i] << ";" << endl;
            }
            Info << "}" << endl;


            Info << "{" << endl;
            Info << "\n    Z = 1;\n\n    T = " << Tfuel << ";" << endl;
            Info << "}" << endl;

            Info << "Fuel index RIF = " << fuelIndexRIF << ", fuel index CFD = " << fuelIndexCFD << endl;

    //        Info << "air composition = " << compositionInAir << endl;

            scalar fuelHv = 0.0;

            if(includeFuelEvaporation)
            {
                fuelHv = parcels.composition().liquids().properties()[0].hl(1e5, Tfuel);
            }

            Info << "Fuel latent heat of evaporation is: " << fuelHv << endl;

            flamelets[0]().initialize
            (
                compositionInAir,
                fuelIndexRIF,
                airT,
                Tfuel,
                fuelHv
            );

            Info << "Stoichiometric mixture fraction is " << stoichMixtureFraction << endl;

            if(!dualFuel)
            {
                combustionProperties.remove("stoichiometricMixtureFraction");
                combustionProperties.add("stoichiometricMixtureFraction", stoichMixtureFraction);
            }
            else
            {
                combustionProperties.remove("stoichiometricMixtureFractionFuel2");
                combustionProperties.add("stoichiometricMixtureFractionFuel2", stoichMixtureFraction);            
            } 
           
        }


        combustionProperties.regIOobject::write();

    }


    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
