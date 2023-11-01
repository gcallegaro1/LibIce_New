OFstream maxOHfile(path/"maxOH"+extension);
OFstream maxTfile(path/"maxT"+extension);


OFstream RoHR(path+"/RoHR"+extension);
OFstream QradOut(path+"/QRad"+extension); //<--- IS IT USEFUL??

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


#ifdef _sparkIgnitionModel

    #ifdef _multipleKinTables
        wordList outputSpecies = flamelets.outputSpecies();
    #else
        wordList outputSpecies = flamelets().outputSpecies();
    #endif
       
    Switch virtualFuel = true;   
    
#endif

#if defined(_tabulatedKinetics) && !defined(_sparkIgnitionModel) 
    
    List<OFstream*> speciesMass(Youtput.size());
    List<OFstream*> speciesMol(Youtput.size());
    List<OFstream*> speciesMolDry(Youtput.size());

    mkDir(path/"species");

    #ifndef _multipleKinTables
        
        forAll(speciesMass, kk)
        {
            speciesMass[kk] = new OFstream(path+"/species/"+flamelets().outputSpecies()[kk]+".mass");
        }
        forAll(speciesMass, kk)
        {
            speciesMol[kk] = new OFstream(path+"/species/"+flamelets().outputSpecies()[kk]+".mol");
        }
        forAll(speciesMolDry, kk)
        {
            speciesMolDry[kk] = new OFstream(path+"/species/"+flamelets().outputSpecies()[kk]+".molDry");
        }
    
    #else
    
        forAll(speciesMass, kk)
        {
            speciesMass[kk] = new OFstream(path+"/species/"+flamelets.outputSpecies()[kk]+".mass");
        }
        forAll(speciesMass, kk)
        {
            speciesMol[kk] = new OFstream(path+"/species/"+flamelets.outputSpecies()[kk]+".mol");
        }
        forAll(speciesMolDry, kk)
        {
            speciesMolDry[kk] = new OFstream(path+"/species/"+flamelets.outputSpecies()[kk]+".molDry");
        }
    
    #endif
    
    
    #ifdef _isEngineSolver
    
        OFstream pollNO(path+"/dryNO"+extension);
        OFstream pollNOLib(path+"/dryNOLib"+extension);
        OFstream pollNOMix(path+"/dryNOMix"+extension);

        OFstream NOxRRAv(path+"/RRNOx"+extension);

        OFstream pollNOWet(path+"/NOWet"+extension);
        OFstream pollNOWetLib(path+"/NOWetLib"+extension);
        OFstream pollNOWetMix(path+"/NOWetMix"+extension);
    
    #endif    
        
#endif

#if defined(_flameletCombustionModel) || defined(_sparkIgnitionModel)

    List<OFstream*> speciesMass(outputSpecies.size());
    List<OFstream*> speciesMol(outputSpecies.size());
    List<OFstream*> speciesMolDry(outputSpecies.size());

    if(!virtualFuel)
    {
        #ifdef _flameletCombustionModel
            forAll(speciesMass, kk)
            {
                if(thermo.composition().contains(outputSpecies[kk]))
                {
                    speciesMass[kk] = new OFstream(path+"/species/"+Y[outputSpeciesIndex[kk]].name()+".mass");
                    speciesMol[kk] = new OFstream(path+"/species/"+Y[outputSpeciesIndex[kk]].name()+".mol");
                    speciesMolDry[kk] = new OFstream(path+"/species/"+Y[outputSpeciesIndex[kk]].name()+".molDry");
                }
            }
        #endif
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

    #ifdef _flameletCombustionModel
        List<OFstream*> pollSpeciesMass(pollutantSpecies.size());
        List<OFstream*> pollSpeciesMol(pollutantSpecies.size());
        List<OFstream*> pollSpeciesMolDry(pollutantSpecies.size());


        {
            forAll(pollSpeciesMass, kk)
            {
                pollSpeciesMass[kk] = new OFstream(path+"/species/poll"+pollutantSpecies[kk]+".mass");
                pollSpeciesMol[kk] = new OFstream(path+"/species/poll"+pollutantSpecies[kk]+".mol");
                pollSpeciesMolDry[kk] = new OFstream(path+"/species/poll"+pollutantSpecies[kk]+".molDry");
            }
        }
        

        #ifdef _isEngineSolver
            OFstream pollNO2(path+"/dryNO2"+extension);
            OFstream pollN2O(path+"/dryN2O"+extension);
            OFstream pollNOCFD(path+"/dryNOCFD"+extension);
            OFstream pollNOCFDRIFSource(path+"/dryNOCFDRIF"+extension);
        #endif
        
    #endif
    
    
    #ifdef _isEngineSolver
        OFstream pollNO(path+"/dryNO"+extension);
    #endif


    #if defined(_sparkIgnitionModel) || defined(_tabulatedKinetics)
        #ifdef _isEngineSolver
            OFstream pollNOLib(path+"/dryNOLib"+extension);
            OFstream pollNOMix(path+"/dryNOMix"+extension);
            OFstream pollNOWet(path+"/wetNO"+extension);
            OFstream pollNOWetLib(path+"/wetNOLib"+extension);
            OFstream pollNOWetMix(path+"/wetNOMix"+extension);  
        #endif 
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
OFstream maxCOut(path/"maxC"+extension);
#endif
