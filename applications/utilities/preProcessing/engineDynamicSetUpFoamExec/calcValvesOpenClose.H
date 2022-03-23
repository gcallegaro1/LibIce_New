bool    detectedEVO = false;
bool    detectedEVC = false;
bool    detectedIVO = false;
bool    detectedIVC = false;



//- Load engineGeometry dictionary with valves minimum lifts

fileName    geometryFileName(args.rootPath()+"/"+args.caseName()+"/constant/engineGeometry");
IFstream    engineGeometryFile(geometryFileName);
dictionary  engineGeometryDict(engineGeometryFile);

const scalar intakeMinLift = readScalar(engineGeometryDict.lookup("intakeValveMinLift"));
const scalar exhaustMinLift = readScalar(engineGeometryDict.lookup("exhaustValveMinLift"));



//- Load intake/exhaust valves lift laws

fileName intakeLiftFileName(args.rootPath()+"/"+args.caseName()+"/constant/intakeValveLift");
IFstream intakeLifts(intakeLiftFileName);

fileName exhaustLiftFileName(args.rootPath()+"/"+args.caseName()+"/constant/exhaustValveLift");
IFstream exhaustLifts(exhaustLiftFileName);

if (!intakeLifts.good())
{
    FatalErrorIn("engineDynamicSetUpFoamExec/calcValvesOpenClose.H")
    << "cannot read from file: " << intakeLiftFileName << endl
        << exit(FatalError);
}

if (!exhaustLifts.good())
{
    FatalErrorIn("engineDynamicSetUpFoamExec/calcValvesOpenClose.H")
    << "cannot read from file: " << exhaustLiftFileName << endl
        << exit(FatalError);
}

graph liftProfileIntake
(
    "intakeValveLift",
    "theta",
    "lift",
    intakeLifts
);

graph liftProfileExhaust
(
    "exhaustValveLift",
    "theta",
    "lift",
    exhaustLifts
);



//- Extract IVO and IVC

forAll(liftProfileIntake.x(), crankI)
{
    //Detect current crank-angle and lift
    scalar currCrank = liftProfileIntake.x()[crankI];
    scalar currLift = liftProfileIntake.y()[crankI];
    
    //Detect next crank-angle and lift
    label nextCrankI = crankI+1;
    if(nextCrankI == liftProfileIntake.x().size())
    {
        nextCrankI = 0;
    }
    
    scalar nextCrank = liftProfileIntake.x()[nextCrankI];
    scalar nextLift = liftProfileIntake.y()[nextCrankI];


    //Detect IVO
    if(currLift <= intakeMinLift)
    {        
        if(nextLift > intakeMinLift) //IVO detected!
        {
            if(!detectedIVO) //Pick up only 1st IVO value found (in case of 2-strokes engines)
            {
                detectedIVO = true;
                IVO = currCrank + ((nextCrank - currCrank)/(nextLift - currLift))*(intakeMinLift - currLift);               
            }
        }
    }
    
    //Detect IVC
    if(currLift >= intakeMinLift)
    {       
        if(nextLift < intakeMinLift) //IVC detected!
        {
            if(!detectedIVC) //Pick up only 1st IVC value found (in case of 2-strokes engines)
            {
                detectedIVC = true;
                IVC = currCrank + ((nextCrank - currCrank)/(nextLift - currLift))*(intakeMinLift - currLift);
            }
        }
    } 
}



//- Extract EVO and EVC

forAll(liftProfileExhaust.x(), crankI)
{
    //Detect current crank-angle and lift
    scalar currCrank = liftProfileExhaust.x()[crankI];
    scalar currLift = liftProfileExhaust.y()[crankI];
    
    //Detect next crank-angle and lift
    label nextCrankI = crankI+1;
    if(nextCrankI == liftProfileExhaust.x().size())
    {
        nextCrankI = 0;
    }
    
    scalar nextCrank = liftProfileExhaust.x()[nextCrankI];
    scalar nextLift = liftProfileExhaust.y()[nextCrankI];


    //Detect EVO
    if(currLift <= exhaustMinLift)
    {        
        if(nextLift > exhaustMinLift) //EVO detected!
        {
            if(!detectedEVO) //Pick up only 1st EVO value found (in case of 2-strokes engines)
            {
                detectedEVO = true;
                EVO = currCrank + ((nextCrank - currCrank)/(nextLift - currLift))*(exhaustMinLift - currLift);               
            }
        }
    }
    
    //Detect EVC
    if(currLift >= exhaustMinLift)
    {       
        if(nextLift < exhaustMinLift) //EVC detected!
        {
            if(!detectedEVC) //Pick up only 1st EVC value found (in case of 2-strokes engines)
            {
                detectedEVC = true;
                EVC = currCrank + ((nextCrank - currCrank)/(nextLift - currLift))*(exhaustMinLift - currLift);
            }
        }
    } 
}



//- Round to n-th decimal place

scalar decimalPlaces = 1;

scalar multiplier = ::pow(10.0, decimalPlaces);

/*
//- DEBUG INFO
Info << "EVO before = " << EVO << endl;
Info << "IVO before = " << IVO << endl;
Info << "EVC before = " << EVC << endl;
Info << "IVC before = " << IVC << endl;
*/

EVO = round(EVO * multiplier) / multiplier;
IVO = round(IVO * multiplier) / multiplier;
EVC = round(EVC * multiplier) / multiplier;
IVC = round(IVC * multiplier) / multiplier;



//- If 2-strokes engine: shift phases with respect to EVO to avoid phases detection over different cycles

if(twoStrokesEngine)
{
    if(IVO < EVO)
    {
        IVO += 360;
    }
    if(EVC < EVO)
    {
        EVC += 360;
    }
    if(IVC < EVO)
    {
        IVC += 360;
    }
}



Info<< "--------------------------------" << endl;
Info<< "    From valves lift laws and specified minimum lifts: " << endl;
Info<< nl<< "    EVO: " << EVO << endl;
Info<< "    IVO: " << IVO << endl;
Info<< "    EVC: " << EVC << endl;
Info<< "    IVC: " << IVC << endl;
Info<< "--------------------------------" << endl;


