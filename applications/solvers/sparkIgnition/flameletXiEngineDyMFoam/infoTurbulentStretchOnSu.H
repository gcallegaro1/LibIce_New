/*
if(includeTurbulentStretchOnSu)
{

    Info << "Max I0Bray = " << max(I0Bray).value() << endl;
    Info << "Min I0Bray = " << min(I0Bray).value() << endl;

    Info << "Max Karlovitz = " << max(Karlovitz).value() << endl;
    Info << "Min Karlovitz = " << min(Karlovitz).value() << endl;

    if(foundPrechamber)
    {
        Info << "Max I0Bray in prechamber = " << chamberMax(I0Bray, mesh, chamberCells)  << endl;
        Info << "Min I0Bray in prechamber = " << chamberMin(I0Bray, mesh, chamberCells) << endl;
        Info << "Max Karlovitz in prechamber = " << chamberMax(Karlovitz, mesh, chamberCells)  << endl;
        Info << "Min Karlovitz in prechamber = " << chamberMin(Karlovitz, mesh, chamberCells) << endl;
    }

}
*/

Info << "Karlovitz max = " << max(Karlovitz).value() << endl;
Info << "Karlovitz min = " << min(Karlovitz).value() << endl;
