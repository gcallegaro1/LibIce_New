
autoPtr<psiReactionThermo> pThermo
(
    psiReactionThermo::New(mesh)
);

psiReactionThermo& thermo = pThermo();


//- Read all fuel mixture fractions
DynamicList< autoPtr<volScalarField> > ZFuelList(0);

forAll(ZFuelNames, fuelI)
{
    word fuelNameI = ZFuelNames[fuelI];
    
    #include "readZFuel.H"
    
    Info << "--> Fuel mixture fraction " << fuelNameI << " successfully read!" << endl;
}


basicSpecieMixture& composition = thermo.composition();
PtrList<volScalarField>& Y = composition.Y();



//- Create global fuel mixture fraction as summation of all ZFuels
volScalarField Z
(
    IOobject
    (
        "Z",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

forAll(Z, cellI)
{
    forAll(ZFuelList, fuelI)
    {
        scalar ZFuelICellI = ZFuelList[fuelI]()[cellI];
        Z[cellI] += ZFuelICellI; //[kg_fuelTot/kg_mix]
    }
}



//- Calculate fuel molecular mass
volScalarField globalFuelMM
(
    IOobject
    (
        "globalFuelMolMass",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

dictionary dataDict(thermo);
PtrList<gasHThermoPhysics> fuelSpecies(ZFuelSpeciesNames.size());

//- Create fuelSpecie for molecular mass calculation
forAll(ZFuelSpeciesNames, fuelI)
{
    word fuelSpeciesNameI = ZFuelSpeciesNames[fuelI];
    
    fuelSpecies.set
    (
        fuelI,
        new gasHThermoPhysics
        (
            thermo.subDict(fuelSpeciesNameI)
        )
    );
    
    Info << "--> Fuel mixture fraction " << ZFuelNames[fuelI] << " is " << fuelSpeciesNameI << " with MM [kg/kmol] = " << fuelSpecies[fuelI].W() << endl;
}

forAll(globalFuelMM, cellI)
{
    forAll(ZFuelList, fuelI)
    {
        scalar YFuelIOfTotFuel = ZFuelList[fuelI]()[cellI] / Z[cellI];  //[kg_fuelI/kg_fuelTot]
        scalar MMFuelI = fuelSpecies[fuelI].W();                      //[kg_fuelI/kmol_fuelI]
        globalFuelMM[cellI] += YFuelIOfTotFuel / MMFuelI;               //[kmol_fuelTot/kg_fuelTot]
    }
    
    globalFuelMM[cellI] = 1.0 / globalFuelMM[cellI];                    //[kg_fuelTot/kmol_fuelTot]
}

globalFuelMM.write();


//- Create fuel molar composition
DynamicList< autoPtr<volScalarField> > XFuelsOfTotFuelList(0);

forAll(ZFuelNames, fuelI)
{
    word fuelNameI = ZFuelNames[fuelI]+"MolFracInGlobFuel";
    
    XFuelsOfTotFuelList.append
    (
        autoPtr<volScalarField>
        (
            new volScalarField
            (
                IOobject
                (
                    fuelNameI,
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh,
                dimensionedScalar("zero", dimless, 0.0),
                zeroGradientFvPatchScalarField::typeName
            )
        )   
    );
    
    Info << "--> Creating field " << fuelNameI  << endl;
}


//- Calculate fuel molar composition
forAll(XFuelsOfTotFuelList, fuelI)
{
    forAll(XFuelsOfTotFuelList[fuelI](), cellI)
    {
        scalar YFuelIOfTotFuel = ZFuelList[fuelI]()[cellI] / Z[cellI];                              //[kg_fuelI/kg_fuelTot]
        scalar MMFuelI = fuelSpecies[fuelI].W();                                                  //[kg_fuelI/kmol_fuelI]
        XFuelsOfTotFuelList[fuelI]()[cellI] = YFuelIOfTotFuel * globalFuelMM[cellI] / MMFuelI;      //[kmol_fuelI/kmol_fuelTot]
    }
    
    XFuelsOfTotFuelList[fuelI]().write();
}




IOdictionary thermophysicalProperties
(
    IOobject
    (
        "thermophysicalProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);



IOdictionary combustionProperties
(
    IOobject
    (
        "combustionProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);


volScalarField rho
(
    IOobject
    (
        "rho",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
//    mesh
    thermo.rho()
);

Info<< "Reading regress variable b\n" << endl;
volScalarField b
(
    IOobject
    (
        "b",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    ),
    mesh
);

Info<< "Reading laminar flame speed Su\n" << endl;
volScalarField Su
(
    IOobject
    (
        "Su",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    ),
    mesh
);

Info<< "Reading field U\n" << endl;
volVectorField U
(
    IOobject
    (
        "U",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    ),
    mesh
);

Info<< "Reading field Eqvr\n" << endl;
volScalarField Eqvr
(
    IOobject
    (
        "Eqvr",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    ),
    mesh
);


volScalarField& p = thermo.p();
const volScalarField& psi = thermo.psi();

const volScalarField& T = thermo.T();

volScalarField& hs = thermo.he();

#include "compressibleCreatePhi.H" 


Info<< "Creating turbulence model\n" << endl;
autoPtr<compressible::momentumTransportModel> turbulence
(
    compressible::momentumTransportModel::New
    (
        rho,
        U,
        phi,
        thermo
    )
);


// * * * Create lists for fieldI analysis
/*
//- Fundamentals
DynamicList<word> fieldsToProcess(0);
DynamicList<dictionary> fieldsToProcessDicts(0);

DynamicList< List< Tuple2<scalar,scalar> > > fieldsToProcessIntervals(0);
DynamicList< autoPtr<volScalarField> > fieldsToProcessOutput(0);

DynamicList< scalarField > fieldsProcessed(0);


//- Additional options
DynamicList< Switch > normalizeVolField(0);


//- Read from dictionary
if (thermo.found("fieldsToProcess"))
{
    List<word> readListOfFields(thermo.lookup< List<word> >("fieldsToProcess"));
    fieldsToProcess.append(readListOfFields);
    
    forAll(fieldsToProcess, fieldI)
    {
        word fieldIDictName = fieldsToProcess[fieldI]+"SubDict";
        
        if (thermo.found(fieldIDictName))
        {
            const dictionary& fieldIDict = thermo.subDict(fieldIDictName);
            fieldsToProcessDicts.append(fieldIDict);
            
            //- Read fieldI intervals to process
            List< Tuple2<scalar,scalar> > fieldIIntervals(fieldIDict.lookup< List< Tuple2<scalar,scalar> > >("fieldIntervals"));
            fieldsToProcessIntervals.append(fieldIIntervals);

            Info << "--> Read from " << fieldIDictName << " : fieldIntervals = " << fieldIIntervals << endl;  //REMOVE fieldIIntervals output!
            
            //- Add a scalarField for fieldI processing
            scalarField fieldIProc(fieldsToProcessIntervals[fieldI].size(), 0.0);
            fieldsProcessed.append(fieldIProc);
            
            
            //- Read fieldI (if present), otherwise create from default field
            #include "readFieldsToProcess.H"
            
            
            //- Read if the user wants to normalize the processed fieldI
            Switch normalizeVolFieldI = false;
            Switch readNormVolFieldI = false;
            readNormVolFieldI = fieldIDict.readIfPresent("normalizeVol", normalizeVolFieldI);
            
            if(readNormVolFieldI)
            {
                Info << "--> Read from " << fieldIDictName << " : normalizeVol = " << normalizeVolFieldI << endl;
            }
            
            normalizeVolField.append(normalizeVolFieldI);
            
        }
        else
        {            
            FatalErrorIn
            (
                "inCylFlowData.C"
            )   << "    --> " << fieldIDictName << " not found in " << thermo.name() << " dictionary. " << nl
                << "        Please add the '" << fieldIDictName << "' in " << thermo.name() << " dictionary" << nl
                << "            or " << nl 
                << "        remove the field " <<  fieldsToProcess[fieldI] << " from 'fieldsToProcess' list in " << thermo.name() << " dictionary."
                << abort(FatalError);
        }
    }
}
*/

