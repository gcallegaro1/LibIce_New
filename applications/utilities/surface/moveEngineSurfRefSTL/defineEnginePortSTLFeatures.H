// * * * * Define enginePortSTL features

//---- Features of ports to handle
//- Number
label portsNumb = engineSurfRefSTLList[surfI].enginePortSTL().size();

//- Names
wordList portsName(portsNumb);

forAll(portsName, portI)
{
    portsName[portI] = engineSurfRefSTLList[surfI].enginePortSTL()[portI].name();
}



//- User-defined imposed displacement:
//  -) imposedAbsTranslation > 0 --> port moved towards
//                                   the piston cylinder head (TDC),
//                                   or the user-defined direction.
//  -) imposedAbsTranslation < 0 --> piston moved opposite to
//                                   the cylinder head (BDC),
//                                   or the user-defined direction.
scalarList portsUserDefDisplacement(portsNumb,0.0);
boolList portsToManualMove(portsNumb,false);

if(translatePortsByUser)
{
    Info << "--------------------------------" << nl << endl;
    
    forAll(portsUserDefDisplacement, portI)
    {
        dictionary portDictI = engineSurfRefSTLList[surfI].enginePortSTL()[portI].dict();
        
        if(portDictI.found("imposedAbsTranslation"))
        { 
            portsUserDefDisplacement[portI] = readScalar(portDictI.lookup("imposedAbsTranslation"));
            portsToManualMove[portI] = true;
            
            Info << "    Sub-region of port-type called " << portsName[portI] 
                    << " will be translated towards the piston TDC (BDC, if negative) position, or the user-defined direction of " << portsUserDefDisplacement[portI]*1e3 
                    << " [mm], according to a user-defined absolute displacement." << nl << endl;
        }
        else
        {
            Info << "    Sub-region of port-type called " << portsName[portI] << " will NOT be moved with a user-defined absolute displacement." << nl << endl;
        }
    }
}
else
{
    if(manualDeformation)
    {
        Info << "--------------------------------" << nl << endl;
        Info << "    All sub-regions of port-type will NOT be moved with a user-defined absolute displacement." << nl << endl;
    }
}
