//- Read fuelI mixture fraction

IOobject headerFieldI
(
    fuelNameI,
    runTime.timeName(),
    mesh,
    IOobject::NO_READ
);

// check if field exists and can be read
if (headerFieldI.typeHeaderOk<volScalarField>(true))
{

    ZFuelList.append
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
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                ),
                mesh
            )
        )   
    );

}
else
{
    FatalErrorIn
    (
        "premixedCombustionData.C"
    )   << "    --> " << fuelNameI << " not found in available fields. " << nl
        << "        Please create the '" << fuelNameI << "' field in the available fields" << nl
        << "            or " << nl 
        << "        check its name in the list of 'fuelMixtureFractions' option."
        << abort(FatalError);
}


//fields.add(ZFuelList[fieldI]);
