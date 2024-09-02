bool    detectedSOI = false;
bool    detectedEOI = false;


//- Define minimum value of injector lift for considering open the injector.
//  Read user-defined value, if present.

fileName    geometryFileName(args.rootPath()+"/"+args.caseName()+"/constant/engineGeometry");
IFstream    engineGeometryFile(geometryFileName);
dictionary  engineGeometryDict(engineGeometryFile);

const scalar injectorMinLift = readScalar(engineGeometryDict.lookup("injectorMinLift"));



//- Load injection lift profile

fileName injectorLiftFileName(args.rootPath()+"/"+args.caseName()+"/constant/injectorLift");
IFstream injectorLifts(injectorLiftFileName);

if (!injectorLifts.good())
{
    FatalErrorIn("engineDynamicSetUpFoamExec/calcInjectionStartEnd.H")
    << "cannot read from file: " << injectorLiftFileName << endl
        << exit(FatalError);
}

graph liftProfileInjector
(
    "injectorLift",
    "theta",
    "lift",
    injectorLifts
);



//- Extract SOI and EOI

forAll(liftProfileInjector.x(), crankI)
{
    //Detect current crank-angle and mass flow rate
    scalar currCrank = liftProfileInjector.x()[crankI];
    scalar currLift = liftProfileInjector.y()[crankI];
    
    //Detect next crank-angle and mass flow rate
    label nextCrankI = crankI+1;
    if(nextCrankI == liftProfileInjector.x().size())
    {
        nextCrankI = 0;
    }
    
    scalar nextCrank = liftProfileInjector.x()[nextCrankI];
    scalar nextLift = liftProfileInjector.y()[nextCrankI];
    

    //Detect SOI
    if(currLift < (injectorMinLift + SMALL))
    {        
        if(nextLift > injectorMinLift) //SOI detected!
        {
            if(!detectedSOI) //Pick up only 1st SOI value found (in case of 2-strokes engines)
            {
                detectedSOI = true;
                SOI = currCrank + ((nextCrank - currCrank)/(nextLift - currLift))*(injectorMinLift - currLift);             
            }
        }
    }
    
    //Detect EOI
    if(currLift > (injectorMinLift - SMALL))
    {       
        if(nextLift < injectorMinLift) //EOI detected!
        {
            if(!detectedEOI) //Pick up only 1st EOI value found (in case of 2-strokes engines)
            {
                detectedEOI = true;
                EOI = currCrank + ((nextCrank - currCrank)/(nextLift - currLift))*(injectorMinLift - currLift);
            }
        }
    } 
}



//- Round to n-th decimal place

scalar decimalPlaces = 1;

scalar multiplier = ::pow(10.0, decimalPlaces);

/*
//- DEBUG INFO
Info << "SOI before = " << SOI << endl;
Info << "EOI before = " << EOI << endl;
*/

SOI = round(SOI * multiplier) / multiplier;
EOI = round(EOI * multiplier) / multiplier;



//- If 2-strokes engine: shift SOI-EOI with respect to EVO to avoid injection detection over different cycles

if(twoStrokesEngine)
{
    if(SOI < EVO)
    {
        SOI += 360;
    }
    if(EOI < EVO)
    {
        EOI += 360;
    }
}



Info<< "--------------------------------" << endl;
Info<< "    From injector lift profile and specified minimum lift: " << endl;
Info<< nl<< "    SOI: " << SOI << endl;
Info<< "    EOI: " << EOI << endl;
Info<< "--------------------------------" << endl;


