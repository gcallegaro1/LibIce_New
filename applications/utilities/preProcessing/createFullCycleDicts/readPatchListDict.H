// STILL TO IMPROVE:
// 1) error if injectors numbers are not correctly initialized (not so strong now)

//Info << args.rootPath() << endl;

fileName    patchListName(args.rootPath()+"/"+args.caseName()+"/system/patchListDict");
IFstream    patchListFile(patchListName);
dictionary  patchListDict(patchListFile);

fileName    tempPatchListName(args.rootPath()+"/"+args.caseName()+"/system/patchListDict_temp");

string      cmd = "cp " + patchListName + " " + tempPatchListName;
systemc(cmd,debug,writeOnlyCommands);

IOdictionary tempPatchListDict
(
    IOobject
    (
        "patchListDict_temp",
        engineCycles.time().system(),
        engineCycles.db(),
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    )
);



//- Read sub-dictionaries

// ***** INTAKE manifold
dictionary  intakeDict(patchListDict.subDict("intake"));

// ---> List of patches: 0=wall; 1=inlet
DynamicList<word> intakePatchesGroups(0);

intakePatchesGroups.append("Wall");     //0=wall
intakePatchesGroups.append("Inlet");    //1=inlet
// <---

//- Read patches: 0=wall; 1=inlet
PtrList<wordList> intakePatches(intakePatchesGroups.size());

forAll(intakePatches, patchI)
{
    intakePatches.set
    (
        patchI,
        new wordList
        (
            intakeDict.lookup(intakePatchesGroups[patchI])
        )
    );
}

if(debug)
{
    Info<< "--------------------------------" << endl;
    Info<< "    INTAKE MANIFOLD patches: " << endl << nl;
    
    forAll(intakePatches, patchI)
    {
        Info<< "    " << intakePatchesGroups[patchI] << ": " << intakePatches[patchI] << endl;
    }
}
else
{
    Info<< "--------------------------------" << endl;
    Info<< "    Read INTAKE MANIFOLD patches " << endl;
}


// ** Read PFI injectors **
DynamicList<dictionary> PFIInjectorDictList(0);

bool foundPFIInjector = false;
bool readPFIInjector = false;
label PFIInjI = 0;

do
{  
    word injectorName("Injector" + Foam::name(PFIInjI+1));
    
    readPFIInjector = intakeDict.isDict(injectorName);
    
    if(readPFIInjector)
    {
        dictionary PFIInjectorI(intakeDict.subDict(injectorName));
        PFIInjectorDictList.append(PFIInjectorI);
        PFIInjI++;
    }	
}
while(readPFIInjector);


//- Check correct list of injectors
label userDefPFInj = 0;
label testPFInjName = 0;
bool foundPFInj = false;
do
{  
    //TEST1
    word injectorName("Injector" + Foam::name(testPFInjName+1));
    
    foundPFInj = intakeDict.isDict(injectorName);
    
    if(foundPFInj)
    {
        userDefPFInj++;
    }
    
    //TEST2
    word injectorName2("Injector0" + Foam::name(testPFInjName+1));
    
    foundPFInj = intakeDict.isDict(injectorName2);
    
    if(foundPFInj)
    {
        userDefPFInj++;
    }
    
    //TEST3
    word injectorName3("Injector00" + Foam::name(testPFInjName+1));
    
    foundPFInj = intakeDict.isDict(injectorName3);
    
    if(foundPFInj)
    {
        userDefPFInj++;
    }
    
    foundPFInj = false;
    testPFInjName++;
}
while(testPFInjName < 100);

if(userDefPFInj > PFIInjI)
{
     FatalErrorIn("createFullCycleDicts/readPatchListDict.H")
        << "wrong definition of injectors in patchListDict -> intake" << endl
        << "Injectors dictionaries MUST be named starting from 1 and without missing any number. " << endl
        << " Exmaple: 'Injector1{...}  Injector2{...}  Injector3{...}' if 3 injectors are present" << endl
            << exit(FatalError);           
}
        
       
//- Read dictionaries
if(PFIInjI == 1)
{
    Info << "    Found n." << PFIInjI << " PFI INJECTORS" << endl;
    foundPFIInjector = true;
}
else if(PFIInjI > 1)
{
    Info << "    Found n." << PFIInjI << " PFI INJECTORS" << endl;
    foundPFIInjector = true;
}
else
{
    Info << "    No PFI INJECTORS found" << endl;
}

PFIInjectorDictList.setSize(PFIInjI);


// - List of SOI
scalarList PFIInjectorsSOI(PFIInjectorDictList.size());

// - List of EOI
scalarList PFIInjectorsEOI(PFIInjectorDictList.size());

// - List of patches for each PFI injector
List< DynamicList<wordList> > PFIInjectorsPatches(PFIInjectorDictList.size());

// ---> List of patches: 0=wall; 1=inlet
DynamicList<word> PFIInjectorsPatchesGroups(0);

PFIInjectorsPatchesGroups.append("Wall");     //0=wall
PFIInjectorsPatchesGroups.append("Inlet");    //1=inlet
// <---

// - Read previous lists
if(foundPFIInjector)
{
    forAll(PFIInjectorDictList, injectorI)
    {
        // - SOI
        PFIInjectorsSOI[injectorI] = readScalar(PFIInjectorDictList[injectorI].lookup("SOI"));
        
        // - EOI
        PFIInjectorsEOI[injectorI] = readScalar(PFIInjectorDictList[injectorI].lookup("EOI")); 
        
        //- Round and rewrite SOI and EOI to n-th decimal place
        {
            scalar decimalPlaces = 1;

            scalar multiplier = ::pow(10.0, decimalPlaces);

            
            //- DEBUG INFO
            //Info << "SOI injector" << injectorI+1 << " before = " << PFIInjectorsSOI[injectorI] << endl;
            //Info << "EOI injector" << injectorI+1 << " before = " << PFIInjectorsEOI[injectorI] << endl;;
            

            PFIInjectorsSOI[injectorI] = round(PFIInjectorsSOI[injectorI] * multiplier) / multiplier;
            PFIInjectorsEOI[injectorI] = round(PFIInjectorsEOI[injectorI] * multiplier) / multiplier;
            
            //- Rewrite 
            dictionary&  injectorIDictTemp(tempPatchListDict.subDict("intake").subDict("Injector" + Foam::name(injectorI+1)));
            injectorIDictTemp.remove("SOI");
            injectorIDictTemp.add("SOI",PFIInjectorsSOI[injectorI]);

            injectorIDictTemp.remove("EOI");
            injectorIDictTemp.add("EOI",PFIInjectorsEOI[injectorI]);
            
            tempPatchListDict.regIOobject::write();
        }
        

        //- Read patches: 0=wall; 1=inlet
        PtrList<wordList> detectedPatches(PFIInjectorsPatchesGroups.size());

        forAll(detectedPatches, patchI)
        {
            detectedPatches.set
            (
                patchI,
                new wordList
                (
                    PFIInjectorDictList[injectorI].lookup(PFIInjectorsPatchesGroups[patchI])
                )
            );
            
            PFIInjectorsPatches[injectorI].append(detectedPatches[patchI]);
        }
        
        PFIInjectorsPatches[injectorI].setSize(PFIInjectorsPatchesGroups.size());
        
        
        // - Check if INTAKE patch is present
        
        if(PFIInjectorsPatches[injectorI][1].size() == 0) //1=inlet
        {
             FatalErrorIn("createFullCycleDicts/readPatchListDict.H")
                << "no inlet patches specified for injector" << injectorI+1 << " in patchListDict -> intake" << endl
                    << exit(FatalError);
        }
    }

}

if(debug)
{
    if(foundPFIInjector)
    {
        forAll(PFIInjectorsPatches, injectorI)
        {
            Info<< "    --------------------------------" << endl;
            Info<< "        PFI INJECTOR" << injectorI+1 << " features and patches: " << endl << nl;
            Info<< "        SOI: " << PFIInjectorsSOI[injectorI] << endl;
            Info<< "        EOI: " << PFIInjectorsEOI[injectorI] << endl;
            
            forAll(PFIInjectorsPatches[injectorI], patchI)
            {
                Info<< "        " << PFIInjectorsPatchesGroups[patchI] << ": " << PFIInjectorsPatches[injectorI][patchI] << endl;
            }
            Info<< "    --------------------------------" << endl;
        }
    }
    else
    {
        Info<< "--------------------------------" << endl;  
    }
}
else
{
    Info<< "    Read PFI INJECTORS " << endl;
    Info<< "--------------------------------" << endl;  
}




// ***** INTAKE valves seat
dictionary  intakeSeatDict(patchListDict.subDict("intakeSeat"));

// ---> List of patches: 0=wall; 1=diagonal
DynamicList<word> intakeSeatPatchesGroups(0);

intakeSeatPatchesGroups.append("Wall");         //0=wall
intakeSeatPatchesGroups.append("Diagonal");     //1=diagonal
// <---

//- Read patches: 0=wall; 1=diagonal
PtrList<wordList> intakeSeatPatches(intakeSeatPatchesGroups.size());

forAll(intakeSeatPatches, patchI)
{
    intakeSeatPatches.set
    (
        patchI,
        new wordList
        (
            intakeSeatDict.lookup(intakeSeatPatchesGroups[patchI])
        )
    );
}

if(debug)
{
    Info<< "--------------------------------" << endl;
    Info<< "    INTAKE VALVES SEAT patches: " << endl << nl;
    
    forAll(intakeSeatPatches, patchI)
    {
        Info<< "    " << intakeSeatPatchesGroups[patchI] << ": " << intakeSeatPatches[patchI] << endl;
    }
}
else
{
    Info<< "--------------------------------" << endl;
    Info<< "    Read INTAKE VALVES SEAT patches " << endl;
}




// ***** INTAKE  valves
dictionary  valveIntakeDict(patchListDict.subDict("valveIntake"));

// ---> List of patches: 0=stem; 1=diagonal; 2=top; 3=side; 4=bottomPlanar; 5=bottomNonPlanar
DynamicList<word> valveIntakePatchesGroups(0);

valveIntakePatchesGroups.append("Stem");            //0=stem
valveIntakePatchesGroups.append("Diagonal");        //1=diagonal
valveIntakePatchesGroups.append("Top");             //2=top
valveIntakePatchesGroups.append("Side");            //3=side
valveIntakePatchesGroups.append("BottomPlanar");    //4=bottomPlanar
valveIntakePatchesGroups.append("BottomNonPlanar"); //5=bottomNonPlanar
// <---

//- Read patches: 0=stem; 1=diagonal; 2=top; 3=side; 4=bottomPlanar; 5=bottomNonPlanar
PtrList<wordList> valveIntakePatches(valveIntakePatchesGroups.size());

forAll(valveIntakePatches, patchI)
{
    valveIntakePatches.set
    (
        patchI,
        new wordList
        (
            valveIntakeDict.lookup(valveIntakePatchesGroups[patchI])
        )
    );
}

if(debug)
{
    Info<< "--------------------------------" << endl;
    Info<< "    INTAKE VALVES patches: " << endl << nl;
    
    forAll(valveIntakePatches, patchI)
    {
        Info<< "    " << valveIntakePatchesGroups[patchI] << ": " << valveIntakePatches[patchI] << endl;
    }
}
else
{
    Info<< "--------------------------------" << endl;
    Info<< "    Read INTAKE VALVES patches " << endl;
}




// ***** EXHAUST manifold
dictionary  exhaustDict(patchListDict.subDict("exhaust"));

// ---> List of patches: 0=wall; 1=outlet
DynamicList<word> exhaustPatchesGroups(0);

exhaustPatchesGroups.append("Wall");    //0=wall
exhaustPatchesGroups.append("Outlet");  //1=outlet
// <---

//- Read patches: 0=wall; 1=outlet
PtrList<wordList> exhaustPatches(exhaustPatchesGroups.size());

forAll(exhaustPatches, patchI)
{
    exhaustPatches.set
    (
        patchI,
        new wordList
        (
            exhaustDict.lookup(exhaustPatchesGroups[patchI])
        )
    );
}

if(debug)
{
    Info<< "--------------------------------" << endl;
    Info<< "    EXHAUST MANIFOLD patches: " << endl << nl;
    
    forAll(exhaustPatches, patchI)
    {
        Info<< "    " << exhaustPatchesGroups[patchI] << ": " << exhaustPatches[patchI] << endl;
    }
}
else
{
    Info<< "--------------------------------" << endl;
    Info<< "    Read EXHAUST MANIFOLD patches " << endl;
}




// ***** EXHAUST valves seat
dictionary  exhaustSeatDict(patchListDict.subDict("exhaustSeat"));

// ---> List of patches: 0=wall; 1=diagonal
DynamicList<word> exhaustSeatPatchesGroups(0);

exhaustSeatPatchesGroups.append("Wall");         //0=wall
exhaustSeatPatchesGroups.append("Diagonal");     //1=diagonal
// <---

//- Read patches: 0=wall; 1=diagonal
PtrList<wordList> exhaustSeatPatches(exhaustSeatPatchesGroups.size());

forAll(exhaustSeatPatches, patchI)
{
    exhaustSeatPatches.set
    (
        patchI,
        new wordList
        (
            exhaustSeatDict.lookup(exhaustSeatPatchesGroups[patchI])
        )
    );
}

if(debug)
{
    Info<< "--------------------------------" << endl;
    Info<< "    EXHAUST VALVES SEAT patches: " << endl << nl;
    
    forAll(exhaustSeatPatches, patchI)
    {
        Info<< "    " << exhaustSeatPatchesGroups[patchI] << ": " << exhaustSeatPatches[patchI] << endl;
    }
}
else
{
    Info<< "--------------------------------" << endl;
    Info<< "    Read EXHAUST VALVES SEAT patches " << endl;
}




// ***** EXHAUST  valves
dictionary  valveExhaustDict(patchListDict.subDict("valveExhaust"));

// ---> List of patches: 0=stem; 1=diagonal; 2=top; 3=side; 4=bottomPlanar; 5=bottomNonPlanar
DynamicList<word> valveExhaustPatchesGroups(0);

valveExhaustPatchesGroups.append("Stem");            //0=stem
valveExhaustPatchesGroups.append("Diagonal");        //1=diagonal
valveExhaustPatchesGroups.append("Top");             //2=top
valveExhaustPatchesGroups.append("Side");            //3=side
valveExhaustPatchesGroups.append("BottomPlanar");    //4=bottomPlanar
valveExhaustPatchesGroups.append("BottomNonPlanar"); //5=bottomNonPlanar
// <---

//- Read patches: 0=stem; 1=diagonal; 2=top; 3=side; 4=bottomPlanar; 5=bottomNonPlanar
PtrList<wordList> valveExhaustPatches(valveExhaustPatchesGroups.size());

forAll(valveExhaustPatches, patchI)
{
    valveExhaustPatches.set
    (
        patchI,
        new wordList
        (
            valveExhaustDict.lookup(valveExhaustPatchesGroups[patchI])
        )
    );
}

if(debug)
{
    Info<< "--------------------------------" << endl;
    Info<< "    EXHAUST VALVES patches: " << endl << nl;
    
    forAll(valveExhaustPatches, patchI)
    {
        Info<< "    " << valveExhaustPatchesGroups[patchI] << ": " << valveExhaustPatches[patchI] << endl;
    }
}
else
{
    Info<< "--------------------------------" << endl;
    Info<< "    Read EXHAUST VALVES patches " << endl;
}




// ***** IN-CYLINDER
dictionary  cylinderDict(patchListDict.subDict("cylinder"));

// ---> List of patches: 0=piston; 1=cylinderHead; 2=liner; 3=crevice; 4=otherWalls
DynamicList<word> cylinderPatchesGroups(0);

cylinderPatchesGroups.append("Piston");         //0=piston
cylinderPatchesGroups.append("CylinderHead");   //1=cylinderHead
cylinderPatchesGroups.append("Liner");          //2=liner
cylinderPatchesGroups.append("Crevice");        //3=crevice
cylinderPatchesGroups.append("OtherWalls");     //4=otherWalls
// <---

//- Read patches: 0=piston; 1=cylinderHead; 2=liner; 3=crevice; 4=otherWalls
PtrList<wordList> cylinderPatches(cylinderPatchesGroups.size());

forAll(cylinderPatches, patchI)
{
    cylinderPatches.set
    (
        patchI,
        new wordList
        (
            cylinderDict.lookup(cylinderPatchesGroups[patchI])
        )
    );
}

if(debug)
{
    Info<< "--------------------------------" << endl;
    Info<< "    IN-CYLINDER patches: " << endl << nl;
    
    forAll(cylinderPatches, patchI)
    {
        Info<< "    " << cylinderPatchesGroups[patchI] << ": " << cylinderPatches[patchI] << endl;
    }
}
else
{
    Info<< "--------------------------------" << endl;
    Info<< "    Read IN-CYLINDER patches " << endl;
}


// ** Read DIRECT injectors **
DynamicList<dictionary> DirectInjectorDictList(0);

bool readDirectInjector = false;
bool foundDirectInjector = false;
label DirectInjI = 0;

do
{  
    word injectorName("Injector" + Foam::name(DirectInjI+1));
    
    readDirectInjector = cylinderDict.isDict(injectorName);
    
    if(readDirectInjector)
    {
        dictionary DirectInjectorI(cylinderDict.subDict(injectorName));
        DirectInjectorDictList.append(DirectInjectorI);
        DirectInjI++;
    }	
}
while(readDirectInjector);


//- Check correct list of injectors
label userDefDirectInj = 0;
label testDirectInjName = 0;
bool foundDirectInj = false;
do
{  
    //TEST1
    word injectorName("Injector" + Foam::name(testDirectInjName+1));
    
    foundDirectInj = cylinderDict.isDict(injectorName);
    
    if(foundDirectInj)
    {
        userDefDirectInj++;
    }
    
    //TEST2
    word injectorName2("Injector0" + Foam::name(testDirectInjName+1));
    
    foundDirectInj = cylinderDict.isDict(injectorName2);
    
    if(foundDirectInj)
    {
        userDefDirectInj++;
    }
    
    //TEST3
    word injectorName3("Injector00" + Foam::name(testDirectInjName+1));
    
    foundDirectInj = cylinderDict.isDict(injectorName3);
    
    if(foundDirectInj)
    {
        userDefDirectInj++;
    }
    
    foundDirectInj = false;
    testDirectInjName++;
}
while(testDirectInjName < 100);

if(userDefDirectInj > DirectInjI)
{
     FatalErrorIn("createFullCycleDicts/readPatchListDict.H")
        << "wrong definition of injectors in patchListDict -> cylinder" << endl
        << "Injectors dictionaries MUST be named starting from 1 and without missing any number. " << endl
        << " Exmaple: 'Injector1{...}  Injector2{...}  Injector3{...}' if 3 injectors are present" << endl
            << exit(FatalError);           
}


//- Read dictionaries
if(DirectInjI == 1)
{
    Info << "    Found n." << DirectInjI << " Direct INJECTORS" << endl;
    foundDirectInjector = true;
}
else if(DirectInjI > 1)
{
    Info << "    Found n." << DirectInjI << " Direct INJECTORS" << endl;
    foundDirectInjector = true;
}
else
{
    Info << "    No Direct INJECTORS found" << endl;
}

DirectInjectorDictList.setSize(DirectInjI);


// - List of SOI
scalarList DirectInjectorsSOI(DirectInjectorDictList.size());

// - List of EOI
scalarList DirectInjectorsEOI(DirectInjectorDictList.size());

// - List of patches for each Direct injector
List< DynamicList<wordList> > DirectInjectorsPatches(DirectInjectorDictList.size());

// ---> List of patches: 0=wall; 1=inlet
DynamicList<word> DirectInjectorsPatchesGroups(0);

DirectInjectorsPatchesGroups.append("Wall");     //0=wall
DirectInjectorsPatchesGroups.append("Inlet");    //1=inlet
// <---

// - Read previous lists
if(foundDirectInjector)
{
    forAll(DirectInjectorDictList, injectorI)
    {
        // - SOI
        DirectInjectorsSOI[injectorI] = readScalar(DirectInjectorDictList[injectorI].lookup("SOI"));
        
        // - EOI
        DirectInjectorsEOI[injectorI] = readScalar(DirectInjectorDictList[injectorI].lookup("EOI")); 
        
        //- Round and rewrite SOI and EOI to n-th decimal place
        {
            scalar decimalPlaces = 1;

            scalar multiplier = ::pow(10.0, decimalPlaces);

            
            //- DEBUG INFO
            //Info << "SOI injector" << injectorI+1 << " before = " << DirectInjectorsSOI[injectorI] << endl;
            //Info << "EOI injector" << injectorI+1 << " before = " << DirectInjectorsEOI[injectorI] << endl;;
            

            DirectInjectorsSOI[injectorI] = round(DirectInjectorsSOI[injectorI] * multiplier) / multiplier;
            DirectInjectorsEOI[injectorI] = round(DirectInjectorsEOI[injectorI] * multiplier) / multiplier;
            
            //- Rewrite 
            dictionary&  injectorIDictTemp(tempPatchListDict.subDict("cylinder").subDict("Injector" + Foam::name(injectorI+1)));
            injectorIDictTemp.remove("SOI");
            injectorIDictTemp.add("SOI",DirectInjectorsSOI[injectorI]);

            injectorIDictTemp.remove("EOI");
            injectorIDictTemp.add("EOI",DirectInjectorsEOI[injectorI]);
            
            tempPatchListDict.regIOobject::write();
        }
        

        //- Read patches: 0=wall; 1=inlet
        PtrList<wordList> detectedPatches(DirectInjectorsPatchesGroups.size());

        forAll(detectedPatches, patchI)
        {
            detectedPatches.set
            (
                patchI,
                new wordList
                (
                    DirectInjectorDictList[injectorI].lookup(DirectInjectorsPatchesGroups[patchI])
                )
            );
            
            DirectInjectorsPatches[injectorI].append(detectedPatches[patchI]);
        }
        
        DirectInjectorsPatches[injectorI].setSize(DirectInjectorsPatchesGroups.size());
        
        
        // - Check if INTAKE patch is present
        
        if(DirectInjectorsPatches[injectorI][1].size() == 0) //1=inlet
        {
             FatalErrorIn("createFullCycleDicts/readPatchListDict.H")
                << "no inlet patches specified for injector" << injectorI+1 << " in patchListDict -> cylinder" << endl
                    << exit(FatalError);
        }
    }

}

if(debug)
{
    if(foundDirectInjector)
    {
        forAll(DirectInjectorsPatches, injectorI)
        {
            Info<< "    --------------------------------" << endl;
            Info<< "        Direct INJECTOR" << injectorI+1 << " features and patches: " << endl << nl;
            Info<< "        SOI: " << DirectInjectorsSOI[injectorI] << endl;
            Info<< "        EOI: " << DirectInjectorsEOI[injectorI] << endl;
            
            forAll(DirectInjectorsPatches[injectorI], patchI)
            {
                Info<< "        " << DirectInjectorsPatchesGroups[patchI] << ": " << DirectInjectorsPatches[injectorI][patchI] << endl;
            }
            Info<< "    --------------------------------" << endl;
        }
    }
    else
    {
        Info<< "--------------------------------" << endl;  
    }
}
else
{
    Info<< "    Read Direct INJECTORS " << endl;
    Info<< "--------------------------------" << endl;  
}


