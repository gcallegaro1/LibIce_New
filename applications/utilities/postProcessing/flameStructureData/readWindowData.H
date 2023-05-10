mkDir(path/"windowData");

OFstream sootMassWindow(path+"/windowData/"+"sootMass.dout");
OFstream sootMassWindowFv(path+"/windowData/"+"sootMassFv.dout");

PtrList<OFstream> speciesMassWindow(0);
PtrList<OFstream> speciesMolWindow(0);
PtrList<OFstream> speciesMolDryWindow(0);
PtrList<OFstream> speciesTotMassWindow(0);
