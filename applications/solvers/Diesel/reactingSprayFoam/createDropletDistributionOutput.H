OFstream dropDistrOut(path/"dropDistr.Bomb");

scalar dMinOut = 1e-6;

scalar dMaxOut = 9e-4;

label nDropOutIntervals = 30;
scalarField dOutIntervals(nDropOutIntervals);

scalarField diamOutValues(nDropOutIntervals);

scalar deltaD = dMaxOut/(scalar(nDropOutIntervals));

forAll(diamOutValues, diami)
{
    diamOutValues[diami] = dMaxOut/(scalar(nDropOutIntervals - diami));
    Info << diami << ": diam = " << diamOutValues[diami] << endl; 
}
