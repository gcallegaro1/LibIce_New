const volScalarField& Tf = flamelets[0]().thermo().T();

scalar maxT = max(Tf).value(); 

reduce(maxT, maxOp<scalar>());

Tflamelet << runTime.timeName() << "\t" << maxT << endl;


if
(
    (!Pstream::parRun())
    ||
    (Pstream::parRun() && Pstream::master())
)
{

    *ChiFlameletPtr[0] << runTime.timeName() << "   " << curChi << endl;

}
