/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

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
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

Application
    dieselFoam

Description
    Solver for diesel spray and combustion.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "basicSprayCloud.H"
#include "psiReactionThermo.H"

#include "dynamicFvMesh.H"
#include "fluidThermophysicalTransportModel.H"
#include "psiReactionThermophysicalTransportModel.H"

#include "RASThermophysicalTransportModel.H"
#include "eddyDiffusivity.H"
#include "multivariateScheme.H"
#include "IFstream.H"
#include "OFstream.H"
#include "Switch.H"
#include "thermoPhysicsTypes.H"

//#include "ODESystem.H"
//#include "psiChemistryModel.H"
//#include "TDACChemistryModel.H"

#include "sootModel.H"

#include "pimpleControl.H"

#include "fixedTotalEnthalpyFvPatchScalarField.H"
#include "gradientTotalEnthalpyFvPatchScalarField.H"
#include "mixedTotalEnthalpyFvPatchScalarField.H"

#include "fixedTotalUnburntEnthalpyFvPatchScalarField.H"
#include "gradientTotalUnburntEnthalpyFvPatchScalarField.H"
#include "mixedTotalUnburntEnthalpyFvPatchScalarField.H"

#include "fvOptions.H"

#include "progressVariable.H"

#include "getVirtualSpeciesComposition.H"

#include "interpolateXY.H"
#include "flameletCombustionLibrary.H"

#include "scalarDissipationRate.H"

#include "premixedChemicalEquilibriumflameletLibrary.H"

typedef gasHThermoPhysics gasMixtureProperties;
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //



int main(int argc, char *argv[])
{

    argList::validOptions.insert("phi", "EquivalenceRatio");

    argList::validOptions.insert("scaleZ", "Z scale factor");
    argList::validOptions.insert("scaleT", "T scale factor");
    argList::validOptions.insert("scaleP", "p scale factor");
    
    argList::addBoolOption
    (
        "fullCycleInit",
        "initialize also EGR field from mixture distribution"
    );
    
    argList::addBoolOption
    (
        "bImposed",
        "initialize fields also on the basis of the regress variable distribution (for already ignited mixtures) - b field must be available"
    );

#   include "setRootCase.H"
#   include "createTime.H"
#   include "createMesh.H"

    const bool fullCycleInit = args.optionFound("fullCycleInit");
    const bool bImposed = args.optionFound("bImposed");

{

    volScalarField Ydefault
    (
        IOobject
        (
            "Ydefault",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0.0) ,
        zeroGradientFvPatchScalarField::typeName

    );

    Ydefault.write();

    volScalarField soot
    (
        IOobject
        (
            "soot",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0.0) ,
        zeroGradientFvPatchScalarField::typeName
    );

    soot.write();

}

    #include "readBasicCombustionProperties.H"
    #include "createFields.H"
    #include "createFieldRefs.H"
    #include "createZZ2.H"
    #include "createFlameletLibrary.H"
    #include "createZDualFuel.H"

    #include "readMultiComponentFuelProperties.H"
    
//#   include "createFvOptions.H"

    #include "createSoot.H"

//#   include "createRefinementField.H"

    #include "createTracers.H"

    volScalarField Tu
    (
        IOobject
        (
            "Tu",
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        T
    );
    
    //- Create EGR field
    word egrFieldName(tableGenDict.lookupOrDefault<word>("egrFieldName", "transpEGR"));
    
    volScalarField EGR
    (
        IOobject
        (
            egrFieldName,
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );
    // - - - - - -
    
    //- Read b field, if bImposed flag is specified
    #include "createRegrVarField.H"
    // - - - - - -

    {
        scalar egr = 0.0;
        scalar eqvr = 0.0;

        if(args.options().found("egr"))
        {
            egr = readScalar(IStringStream(args.options()["egr"])());
            Info << "Setting egr to " << egr << endl;

            EGR = dimensionedScalar("egr", dimless, egr);
            forAll(EGR.boundaryField(), patchi)
            {
                EGR.boundaryFieldRef()[patchi] = egr;
            }
        }

        if(args.options().found("phi"))
        {
            eqvr = readScalar(IStringStream(args.options()["phi"])());

            scalar stoichAFRatio;
            // Can be imporved changing all flameletCombustionLibrary consistently
            if (isA<premixedChemicalEquilibriumflameletLibrary>(*flamelets))
            {
                const premixedChemicalEquilibriumflameletLibrary& flam = dynamic_cast<premixedChemicalEquilibriumflameletLibrary&>(*flamelets);
                stoichAFRatio = flam.alphaSt();
            }
            else
            {
                // NOTE: keeping for compatibility, but this is correct only without EGR. 
                // Here I assume that the stoichiometricMixtureFraction of the tabulation is computed at 0% EGR
                stoichAFRatio = 1.0 / (flamelets->stoichiometricMixtureFraction()) - 1.0;
            }
            // Actual AFR
            scalar alpha{stoichAFRatio/::max(eqvr, SMALL)};

            Info << "Setting phi to " << eqvr << endl;
            Info << "Stoichiometric AF ratio = " << stoichAFRatio << endl;
            Info << "AF ratio = " << alpha << endl;

            scalar z = (1. - egr)/(alpha + 1.);
            Info << "z = " << z << endl;

            Z.ref() = z;
            Z.correctBoundaryConditions();
            Z.write();
        }
    }

    if(args.options().found("scaleZ"))
    {
        Info << "pre scale, Z max = " << max(Z).value() << ", Z min = " << min(Z).value() << endl;
        scalar zScaleFactor = readScalar(IStringStream(args.options()["scaleZ"])());
        forAll(Z, celli)
        {
            Z[celli] = Z[celli]*zScaleFactor;
        }
        Z.correctBoundaryConditions();
        Info << "post scale, Z max = " << max(Z).value() << ", Z min = " << min(Z).value() << endl;
        Z.write();
    }

    if(args.options().found("scaleP"))
    {
        Info << "pre scale, p max = " << max(p).value() << ", p min = " << min(p).value() << endl;
        scalar pScaleFactor = readScalar(IStringStream(args.options()["scaleP"])());
        forAll(p, celli)
        {
            p[celli] = p[celli]*pScaleFactor;
        }
        p.correctBoundaryConditions();
        Info << "post scale, p max = " << max(p).value() << ", p min = " << min(p).value() << endl;
        p.write();
    }
    
    if(fullCycleInit)
    { 
        #include "fullCycleInit.H"
    }

    if(args.options().found("scaleT"))
    {

        scalar tScaleFactor = readScalar(IStringStream(args.options()["scaleT"])());

        volScalarField c0
        (
            IOobject
            (
                "c0",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            mesh,
            dimensionedScalar("zero", dimless, 0.0),
            zeroGradientFvPatchScalarField::typeName
        );

        c0 = flamelets->c0
        (
            runTime.deltaTValue(),Z,Z2,c,c2,0.0*Chi,Tu,p,ShSource
        );

        c0.correctBoundaryConditions();
        
        //- Create normalized progress variable 
        volScalarField normalizedC
        (
            IOobject
            (
                "normalizedC",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            mesh,
            dimensionedScalar("zero", dimless, 0.0),
            zeroGradientFvPatchScalarField::typeName
        );

        if(bImposed)
        {
            //- Initialize cMax
            cMax = flamelets->cMax
            (
                runTime.deltaTValue(),Z,Z2,c,c2,0.0*Chi,Tu,p,ShSource
            );
            
            cMax.correctBoundaryConditions();
            
            //- Initialize normalized and not-normalized progress variable according to the imposed b field           
            normalizedC = 1.0 - bImposedField();
            c = (cMax - c0) * normalizedC;
            normalizedC.correctBoundaryConditions();
        }
        else
        {
            //- Initialize normalized progress variable assuming unburned mixture only
            c = 0.0;
        }
        
        c.correctBoundaryConditions();
        
        Info << "INIT max c = " << max(c).value() << ", max c0 = " << max(c0).value() << ", max cMax = " << max(cMax).value()
            << ", min c = " << min(c).value() << ", min c0 = " << min(c0).value() << ", min cMax = " << min(cMax).value() << endl;

        c.write();
        c0.write();
        cMax.write();



        #include "updateComposition.H"

        forAll(Y, ns)
        {
            Info << "initial " << Y[ns].name() << " mass = " << fvc::domainIntegrate(rho*Y[ns]).value() << " kg" << endl;
            Y[ns].write();
        }

        volScalarField Tcorr = T;
        forAll(Tcorr, celli)
        {
            Tcorr[celli] = T[celli]*tScaleFactor;
        }


        PtrList<gasMixtureProperties> gasProperties(Y.size());
        forAll(gasProperties, i)
        {
            gasProperties.set
            (
                i,
                new gasMixtureProperties
                (
                    thermo.subDict(composition.Y()[i].name())
                )
            );
        }

        forAll(hs, celli)
        {
            gasHThermoPhysics mixture = 0.0 * gasProperties[0];
            forAll(Y, ns)
            {
                mixture += Y[ns][celli] / gasProperties[ns].W() * gasProperties[ns];
            }

            hs[celli] = mixture.Hs(p[celli], Tcorr[celli]);
        }


        Info << "pre scale, T max = " << max(T).value() << ", T min = " << min(T).value() << endl;

        thermo.correct();
        rho = thermo.rho();

        Info << "post scale, T max = " << max(T).value() << ", T min = " << min(T).value() << endl;

        T.write();

    }

    Info << "Field Initialization" << endl;

    volScalarField c0
    (
        IOobject
        (
            "c0",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName

    );

    c0 = flamelets->c0
    (
        runTime.deltaTValue(),Z,Z2,c,c2,0.0*Chi,Tu,p,ShSource
    );

    c0.correctBoundaryConditions();
    
    //- Create normalized progress variable 
    volScalarField normalizedC
    (
        IOobject
        (
            "normalizedC",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    if(bImposed)
    {
        //- Initialize cMax
        cMax = flamelets->cMax
        (
            runTime.deltaTValue(),Z,Z2,c,c2,0.0*Chi,Tu,p,ShSource
        );
        
        cMax.correctBoundaryConditions();
        
        //- Initialize normalized and not-normalized progress variable according to the imposed b field           
        normalizedC = 1.0 - bImposedField();
        c = (cMax - c0) * normalizedC;
        normalizedC.correctBoundaryConditions();
    }
    else
    {
        //- Initialize normalized progress variable assuming unburned mixture only
        c = 0.0;
    }

    //c = c0;
    c.correctBoundaryConditions();
    
    Info << "INIT max c = " << max(c).value() << ", max c0 = " << max(c0).value() << ", max cMax = " << max(cMax).value()
        << ", min c = " << min(c).value() << ", min c0 = " << min(c0).value() << ", min cMax = " << min(cMax).value() << endl;

    c.write();
    c0.write();
    cMax.write();

    #include "updateComposition.H"
    
    if(isDualFuel)
    {
        #include "setMultiComponentFuelSpecies.H"
    }
    
    forAll(Y, ns)
    {
        Info << "initial " << Y[ns].name() << " mass = " << fvc::domainIntegrate(rho*Y[ns]).value() << " kg" << ", min = " << min(Y[ns]).value() << ", max = " << max(Y[ns]).value() << endl;
        Y[ns].write();
    }
    
    
    c.write();
    c0.write();
    cMax.write();

    Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;


    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
