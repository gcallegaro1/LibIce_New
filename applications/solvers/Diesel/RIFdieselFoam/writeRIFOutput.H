if
(
    (!Pstream::parRun())
    ||
    (Pstream::parRun() && Pstream::master())
)
{


    #ifdef _dualFuelRIF
    for(label curFile = 0; curFile < nTotalFlamelets; curFile++)
    #else       
    for(label curFile = 0; curFile < nFlamelets; curFile++)
    #endif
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

#ifdef _dualFuelRIF
scalarField maxTFlamelet(nTotalFlamelets, 0);
#else       
scalarField maxTFlamelet(nFlamelets, 0);
#endif

#ifdef _dualFuelRIF
for(label nf = 0; nf < nTotalFlamelets; nf++)
#else
for(label nf = 0; nf < nFlamelets; nf++)
#endif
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



    #ifdef _dualFuelRIF
    for(label curFile = 0; curFile < nTotalFlamelets; curFile++)
    #else
    for(label curFile = 0; curFile < nFlamelets; curFile++)
    #endif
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
