OFstream maxOHfile(path/"maxOH"+extension);
OFstream maxTfile(path/"maxT"+extension);


OFstream RoHR(path+"/RoHR"+extension);
OFstream QradOut(path+"/QRad"+extension);

OFstream ahrrOut(path+"/ahrr"+extension);

OFstream totFuelBomb(path+"/totFuel"+extension);
OFstream deltaMassBomb(path+"/deltaMass"+extension);

OFstream maxZBomb(path+"/maxZ"+extension);


scalar vForAhrr(0);

if(thermo.found("vForAhrr"))
{
    vForAhrr = readScalar(thermo.lookup("vForAhrr"));
}

mkDir(path/"species");

#ifdef _flameletCombustionModel

List<OFstream*> speciesMass(outputSpecies.size());
List<OFstream*> speciesMol(outputSpecies.size());
List<OFstream*> speciesMolDry(outputSpecies.size());


if(!virtualFuel)
{
    forAll(speciesMass, kk)
    {
        if(thermo.composition().contains(outputSpecies[kk]))
        {
            speciesMass[kk] = new OFstream(path+"/species/"+Y[outputSpeciesIndex[kk]].name()+".mass");
            speciesMol[kk] = new OFstream(path+"/species/"+Y[outputSpeciesIndex[kk]].name()+".mol");
            speciesMolDry[kk] = new OFstream(path+"/species/"+Y[outputSpeciesIndex[kk]].name()+".molDry");
        }
    }
}
else
{
    forAll(speciesMass, kk)
    {
        speciesMass[kk] = new OFstream(path+"/species/"+outputSpecies[kk]+".mass");
        speciesMol[kk] = new OFstream(path+"/species/"+outputSpecies[kk]+".mol");
        speciesMolDry[kk] = new OFstream(path+"/species/"+outputSpecies[kk]+".molDry");
    }
}


List<OFstream*> pollSpeciesMass(pollutantSpecies.size());
List<OFstream*> pollSpeciesMol(pollutantSpecies.size());
List<OFstream*> pollSpeciesMolDry(pollutantSpecies.size());

mkDir(path/"species");

{
    forAll(pollSpeciesMass, kk)
    {
        pollSpeciesMass[kk] = new OFstream(path+"/species/poll"+pollutantSpecies[kk]+".mass");
        pollSpeciesMol[kk] = new OFstream(path+"/species/poll"+pollutantSpecies[kk]+".mol");
        pollSpeciesMolDry[kk] = new OFstream(path+"/species/poll"+pollutantSpecies[kk]+".molDry");
    }
}

#ifdef _isEngineSolver
OFstream pollNO(path+"/dryNO"+extension);
OFstream pollNO2(path+"/dryNO2"+extension);
OFstream pollN2O(path+"/dryN2O"+extension);
OFstream pollNOCFD(path+"/dryNOCFD"+extension);
OFstream pollNOCFDRIFSource(path+"/dryNOCFDRIF"+extension);
#endif



#endif

scalar pInit0 = p.weightedAverage(mesh.V()).value();
scalar curPFromRif = pInit0;

OFstream rifPav(path+"/rifp"+extension);

OFstream gammaCyl(path+"/gammaCyl"+extension);

scalar curWork = 0;
scalar curAhrrWork = 0;
scalar cumAhrrWork = 0;

OFstream cylAhrr(path+"/cylAhrr"+extension);
OFstream cylWork(path+"/cylWork"+extension);

scalar globRoHR = 0;

OFstream cumRoHROut(path+"/cumRoHR"+extension);
OFstream isftOut(path+"/isfc"+extension);

OFstream sootAv(path+"/sootAv"+extension);
OFstream sootCFDAv(path+"/sootCFDAv"+extension);
OFstream sootMass(path+"/sootMass"+extension);
OFstream sootMassCFD(path+"/sootMassCFD"+extension);

OFstream isfc(path+"/isfc"+extension);

scalar cumEvapMass = 0;

#ifdef _tabulatedKinetics
OFstream maxCOut(path/"maxC.Bomb");
#endif
