if
(
    (!Pstream::parRun())
    ||
    (Pstream::parRun() && Pstream::master())
)
{



    for(label curFile = 0; curFile < nFlamelets; curFile++)
    {
        if
        (
            activeFlamelets[curFile]
        )
        {
            *ChiFlameletPtr[curFile] << runTime.timeName() << "   " << ChiStOutput[curFile] << endl;
        }
    }

}

scalarField maxTFlamelet(nFlamelets, 0);

for(label nf = 0; nf < nFlamelets; nf++)
{

    const volScalarField& Tf = flamelets[nf]().thermo().T();

    maxTFlamelet[nf] = max(Tf).value();

    //*TFlameletPtr[nf] << runTime.timeName() << "\t" <<  maxTFlamelet[nf] << endl;
}

if
(
    (!Pstream::parRun())
    ||
    (Pstream::parRun() && Pstream::master())
)
{



    for(label curFile = 0; curFile < nFlamelets; curFile++)
    {

/*
        if
        (
            activeFlamelets[curFile]
        )
*/
        {
            *TFlameletPtr[curFile] << runTime.timeName() << "   " << maxTFlamelet[curFile] << endl;
        }
    }
}
