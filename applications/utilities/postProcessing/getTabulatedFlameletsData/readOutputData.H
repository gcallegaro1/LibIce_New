
//labelList outputSpeciesToGetIndex(outputSpeciesToGet.size(), -1);

fileName path = args.globalCaseName();

mkDir(path/"averageData");

OFstream Pav(path+"/averageData/"+"p.dout");

//OFstream dpdtAv(path+"/averageData/"+"dpdt.dout");

OFstream Tav(path+"/averageData/"+"t.dout");

OFstream airInStoichZ(path+"/averageData/"+"airInZStoich.dout");

OFstream maxOHValue(path+"/averageData/"+"maxOHValue.dout");
OFstream maxTValue(path+"/averageData/"+"maxTValue.dout");
OFstream maxCH2OValue(path+"/averageData/"+"maxCH2OValue.dout");

OFstream OHLength(path+"/averageData/"+"maxOHPos.dout");
OFstream CH2OLength(path+"/averageData/"+"maxCH2OPos.dout");

//OFstream LOLength(path+"/averageData/"+"LOL.dout");
OFstream FLength(path+"/averageData/"+"FLength.dout");

PtrList<OFstream> LOLOHLengths(liftOffOHCoeffs.size());
PtrList<OFstream> LOLTLengths(liftOffTValues.size());

forAll(LOLOHLengths, kk)
{
    LOLOHLengths.set
    (
        kk,
        new OFstream(path + "/averageData/" + "LOLOH" + Foam::name(liftOffOHCoeffs[kk]*100) +  "pct.dout")
    );
}

forAll(LOLTLengths, kk)
{
    LOLTLengths.set
    (
        kk,
        new OFstream(path+"/averageData/"+"LOLT" + Foam::name(liftOffTValues[kk]) + "K.dout")
    );
}

OFstream maxOHLoc(path+"/averageData/"+"maxOH.dout");
OFstream maxTLoc(path+"/averageData/"+"maxT.dout");


OFstream ReactivePen(path+"/averageData/"+"Sr.dout");

OFstream sootMass(path+"/averageData/"+"sootMass.dout");

OFstream maxSVF(path+"/averageData/"+"Xsm.dout");
OFstream maxSPS(path+"/averageData/"+"SPSXsm.dout");
OFstream maxFvValue(path+"/averageData/"+"maxFvValue.dout");

PtrList<OFstream> speciesMass(0);
PtrList<OFstream> speciesMol(0);
PtrList<OFstream> speciesMolDry(0);

PtrList<OFstream> speciesTotMass(0);

//List<OFstream*> speciesMass(nSpeciesInOutput);
//List<OFstream*> speciesMol(nSpeciesInOutput);
//List<OFstream*> speciesMolDry(nSpeciesInOutput);

/*
mkDir(path+"/averageData/species");

label curFile = 0;

forAll(speciesMass, kk)
{
    if(isChemicalSpecies[kk])
    {
        speciesMass[curFile] = new OFstream(path+"/averageData/species/"+outputSpeciesToGet[kk]+".mass");
        speciesMol[curFile] = new OFstream(path+"/averageData/species/"+outputSpeciesToGet[kk]+".mol");
        speciesMolDry[curFile] = new OFstream(path+"/averageData/species/"+outputSpeciesToGet[kk]+".molDry");
        curFile++;
    }

}
*/
