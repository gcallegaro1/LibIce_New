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
OFstream debugSu(path+"/debugSu"+extension);

//- Flag to initialize debugSu only once
bool initDebugSu = true; 


//- Create total mass output for each species
List<OFstream*> speciesTotMassOut(Y.size());

forAll(speciesTotMassOut, kk)
{
    speciesTotMassOut[kk] = new OFstream(path+"/tot"+Y[kk].name()+".mass");
}

//- Create SuInfo to extract min and max Su values and their cell info
struct SuInfo
{
    scalar value;
    label cell;
    scalar P, Tu, Eqvr, actualEGR;
};

if(Pstream::master() || !Pstream::parRun())
{
    //- Initialize debug
    debug << "CA[deg]" << "\t"          //1
        << "min_T[K]" << "\t"           //2
        << "max_T[K]" << "\t"           //3
        << "min_P[bar]" << "\t"         //4
        << "max_P[bar]" << "\t"         //5
        << "min_b[-]" << "\t"           //6
        << "max_b[-]" << "\t"           //7
        << "min_Xi[-]" << "\t"          //8
        << "max_Xi[-]" << "\t"          //9
        << "min_XiEqStar[-]" << "\t"    //10
        << "max_XiEqStar[-]" << endl;   //11
}
