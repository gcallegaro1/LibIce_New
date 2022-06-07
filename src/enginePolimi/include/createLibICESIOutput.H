OFstream Pav(path+"/p"+extension);
OFstream Tav(path+"/t"+extension);
OFstream Tuav(path+"/tu"+extension);
OFstream kav(path+"/k"+extension);
OFstream epsav(path+"/epsilon"+extension);
OFstream uprimeav(path+"/uprime"+extension);
OFstream burntMass(path+"/burntMass"+extension);
OFstream fracBurnt(path+"/fracBurnt"+extension);

OFstream NOxRRAv(path+"/RRNOx"+extension);
OFstream NOxMass(path+"/NOxMass"+extension);

OFstream XiOut(path+"/Xi"+extension);
OFstream fKernelOut(path+"/flameKernel"+extension);
OFstream flameSurfOut(path+"/flameSurf"+extension);


OFstream debug(path+"/debug"+extension);


//- Create total mass output for each species
List<OFstream*> speciesTotMassOut(Y.size());

forAll(speciesTotMassOut, kk)
{
    speciesTotMassOut[kk] = new OFstream(path+"/tot"+Y[kk].name()+".mass");
}


if(Pstream::master() || !Pstream::parRun())
{
    //- Initialize debug
    debug << "CA[deg]" << "\t" 
    << "minT[K]" << "\t" << "maxT[K]" << "\t"
    << "minP[bar]" << "\t" << "maxP[bar]" << endl;
}
