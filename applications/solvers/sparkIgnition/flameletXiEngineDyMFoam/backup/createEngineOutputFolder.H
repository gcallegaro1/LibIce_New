mkDir(path/"output");

word startTimeName = runTime.timeName();

OFstream sootAvOutput(path+"/output/sootAv.Cyl."+startTimeName);

OFstream PavOutput(path+"/output/p.Cyl."+startTimeName);
OFstream TavOutput(path+"/output/t.Cyl."+startTimeName);
OFstream TuavOutput(path+"/output/tu.Cyl."+startTimeName);

OFstream kavOutput(path+"/output/k.Cyl."+startTimeName);
OFstream epsavOutput(path+"/output/eps.Cyl."+startTimeName);
OFstream uprimeavOutput(path+"/output/uprime.Cyl."+startTimeName);


OFstream massBalOutput(path+"/output/massBal.Cyl."+startTimeName);

OFstream volumeOutput(path+"/output/vol.Cyl."+startTimeName);


OFstream engineCoNOutput(path+"/output/CoNum.Cyl."+startTimeName);

OFstream RoHROutput(path+"/output/RoHR.Cyl."+startTimeName);
OFstream totHeatOutOutput(path+"/output/totHeat.Cyl."+startTimeName);

OFstream heatOutput(path+"/output/heat.Cyl."+startTimeName);

OFstream cumRoHROutput(path+"/output/cumRoHR.Cyl."+startTimeName);
scalar globRoHROutput = 0.0;


OFstream NOxMassOutput(path+"/output/NOxMass.Cyl."+startTimeName);
OFstream sootMassOutput(path+"/output/sootMass.Cyl."+startTimeName);

List<OFstream*> speciesMassOutput(flamelets().outputSpecies().size());
List<OFstream*> speciesMolOutput(flamelets().outputSpecies().size());
List<OFstream*> speciesMolDryOutput(flamelets().outputSpecies().size());

mkDir(path/"output/species");

forAll(speciesMassOutput, kk)
{
    speciesMassOutput[kk] = new OFstream(path+"/output/species/"+flamelets().outputSpecies()[kk]+".mass."+startTimeName);
}
forAll(speciesMolOutput, kk)
{
    speciesMolOutput[kk] = new OFstream(path+"/output/species/"+flamelets().outputSpecies()[kk]+".mol."+startTimeName);
}
forAll(speciesMolDryOutput, kk)
{
    speciesMolDryOutput[kk] = new OFstream(path+"/output/species/"+flamelets().outputSpecies()[kk]+".molDry."+startTimeName);
}

OFstream burntMassOutput(path+"/output/burntMass.Cyl."+startTimeName);
OFstream fracBurntOutput(path+"/output/fracBurnt.Cyl."+startTimeName);
OFstream deltaMassOutput(path+"/output/deltaMass.Cyl."+startTimeName);

OFstream pollNOOutput(path+"/output/dryNO.Cyl."+startTimeName);
OFstream pollNOLibOutput(path+"/output/dryNOLib.Cyl."+startTimeName);
OFstream pollNOMixOutput(path+"/output/dryNOMix.Cyl."+startTimeName);

OFstream NOxRRAvOutput(path+"/output/RRNOx.Cyl."+startTimeName);

OFstream pollNOWetOutput(path+"/output/NOWet.Cyl."+startTimeName);
OFstream pollNOWetLibOutput(path+"/output/NOWetLib.Cyl."+startTimeName);
OFstream pollNOWetMixOutput(path+"/output/NOWetMix.Cyl."+startTimeName);

OFstream NOxTotMassOutput(path+"/output/NOxMass.Cyl."+startTimeName);

List<OFstream*> speciesTotMassOutput(Y.size());

forAll(speciesTotMassOutput, kk)
{
    speciesTotMassOutput[kk] = new OFstream(path+"/output/tot"+Y[kk].name()+".mass."+startTimeName);
}

OFstream totFuelOutput(path+"/output/totFuel.Cyl."+startTimeName);
OFstream cylAhrrOutput(path+"/output/cylAhrr.Cyl."+startTimeName);
OFstream gammaCylOutput(path+"/output/gammaCyl.Cyl."+startTimeName);

OFstream cMaxOutput(path+"/output/maxC.Cyl."+startTimeName);
