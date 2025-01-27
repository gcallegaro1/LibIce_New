// * * * * Define engineValveSTL features

//---- Features of valves to handle
//- Number
label valvesNumb = engineSurfRefSTLList[surfI].engineValveSTL().size();

//- Names
wordList valvesName(valvesNumb);

forAll(valvesName, valveI)
{
    valvesName[valveI] = engineSurfRefSTLList[surfI].engineValveSTL()[valveI].name();
}



//- User-defined imposed lift:
//  -) imposedAbsLift = 0 --> valve diagonal overlapped
//                            to its seat.
//  -) imposedAbsLift = minLift --> valve opened to its
//                                  minimum lift.
//  -) imposedAbsLift = -1e-4 --> valve closed with an
//                                interference of -0.1 [mm].
scalarList valvesUserDefDisplacement(valvesNumb,0.0);
boolList valvesToManualMove(valvesNumb,false);

if(translateValvesByUser)
{
    Info << "--------------------------------" << nl << endl;
    
    forAll(valvesUserDefDisplacement, valveI)
    {
        dictionary valveDictI = engineSurfRefSTLList[surfI].engineValveSTL()[valveI].dict();
        
        if(valveDictI.found("imposedAbsLift"))
        { 
            valvesUserDefDisplacement[valveI] = readScalar(valveDictI.lookup("imposedAbsLift"));
            valvesToManualMove[valveI] = true;
            
            Info << "    Sub-region of valve-type called " << valvesName[valveI] 
                    << " will be opened (closed, if negative) of " << valvesUserDefDisplacement[valveI]*1e3 
                    << " [mm] with respect to its seat, according to a user-defined absolute displacement." << nl << endl;
        }
        else
        {
            Info << "    Sub-region of valve-type called " << valvesName[valveI] << " will NOT be moved with a user-defined absolute displacement." << nl << endl;
        }
    }
}
else
{
    if(manualDeformation)
    {
        Info << "--------------------------------" << nl << endl;
        Info << "    All sub-regions of valve-type will NOT be moved with a user-defined absolute displacement." << nl << endl;
    }
}
