    volScalarField normalizedCFresh
    (
        IOobject
        (
            "normalizedCFresh",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );
    
    {
        #include "updateCompositionSACI.H"  
    }
