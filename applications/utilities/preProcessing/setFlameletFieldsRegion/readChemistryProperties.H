

scalar Tfuel
(
    readScalar
    (
        chemistry.lookup
        (
            "Tfuel"
        )
    )

);

wordList speciesInAir
(
    chemistry.lookup("speciesInAir")
);



Switch includeFuelEvaporation = false;

if(combustionProperties.found("includeFuelEvaporation"))
{
    includeFuelEvaporation = Switch(combustionProperties.lookup("includeFuelEvaporation"));
}
