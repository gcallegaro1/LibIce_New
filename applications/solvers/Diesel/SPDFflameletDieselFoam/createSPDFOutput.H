OFstream Zav(path/"totZ.Bomb");
OFstream SPDFZav(path/"totSPDZ.Bomb");

OFstream maxZ2av(path/"maxZ2.Bomb");
OFstream maxSPDFZ2av(path/"maxSPDF2.Bomb");

OFstream WienerErrAv(path/"WienerFuelErr.Bomb");


List<OFstream*> dichotomicOut(nStochasticFields);

forAll(dichotomicOut, kk)
{
    dichotomicOut[kk] = new OFstream(path/"dichotomicSum"+Foam::name(kk)+".Bomb");
}

OFstream sumDichotomic(path/"sumDichotomic.Bomb");
OFstream sumDichotomicX(path/"sumDichotomicX.Bomb");
OFstream sumDichotomicY(path/"sumDichotomicY.Bomb");
OFstream sumDichotomicZ(path/"sumDichotomicZ.Bomb");

/*
List<OFstream*> dichotomicOutX(nStochasticFields);
List<OFstream*> dichotomicOutY(nStochasticFields);
List<OFstream*> dichotomicOutZ(nStochasticFields);

forAll(dichotomicOutX, kk)
{
    dichotomicOutX[kk] = new OFstream(path/"dichotomicSumX"+Foam::name(kk)+".Bomb");
    dichotomicOutY[kk] = new OFstream(path/"dichotomicSumY"+Foam::name(kk)+".Bomb");
    dichotomicOutZ[kk] = new OFstream(path/"dichotomicSumZ"+Foam::name(kk)+".Bomb");
}
*/

OFstream dichotomicMeanX(path/"dichotomicMeanX.Bomb");
OFstream dichotomicMeanY(path/"dichotomicMeanY.Bomb");
OFstream dichotomicMeanZ(path/"dichotomicMeanZ.Bomb");

OFstream dichotomicVarX(path/"dichotomicVarX.Bomb");
OFstream dichotomicVarY(path/"dichotomicVarY.Bomb");
OFstream dichotomicVarZ(path/"dichotomicVarZ.Bomb");

OFstream iterOut(path/"iterOut.Bomb");

OFstream maxSPDFC(path/"spdfMaxC.Bomb");

OFstream spdfRoHROut(path/"spdfRoHR.Bomb");

OFstream maxSPDFTOut(path/"spdfMaxT.Bomb");

