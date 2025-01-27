// * * * * Define crankConRodPistonSTL features

//---- Features of pistons to handle
//- Number
label pistonsNumb = engineSTL.crankConRodPistonSTL().size();

//- Names
wordList pistonsName(pistonsNumb);

forAll(pistonsName, pistonI)
{
    pistonsName[pistonI] = engineSTL.crankConRodPistonSTL()[pistonI].name();
}



//- User-defined imposed displacement:
//  -) imposedAbsTranslation > 0 --> piston moved towards
//                                   the cylinder head (TDC).
//  -) imposedAbsTranslation < 0 --> piston moved opposite to
//                                   the cylinder head (BDC).
scalarList pistonsUserDefDisplacement(pistonsNumb,0.0);
boolList pistonsToManualMove(pistonsNumb,false);

if(translatePistonsByUser)
{
    Info << "--------------------------------" << nl << endl;
    
    forAll(pistonsUserDefDisplacement, pistonI)
    {
        dictionary pistonDictI = engineSTL.crankConRodPistonSTL()[pistonI].dict();
        
        if(pistonDictI.found("imposedAbsTranslation"))
        { 
            pistonsUserDefDisplacement[pistonI] = readScalar(pistonDictI.lookup("imposedAbsTranslation"));
            pistonsToManualMove[pistonI] = true;
            
            Info << "    Piston called " << pistonsName[pistonI] 
                    << " will be translated towards its TDC (BDC, if negative) position of " << pistonsUserDefDisplacement[pistonI]*1e3 
                    << " [mm], according to a user-defined absolute displacement." << nl << endl;
        }
        else
        {
            Info << "    Piston called " << pistonsName[pistonI] << " will NOT be moved with a user-defined absolute displacement." << nl << endl;
        }
    }
}
else
{
    if(manualDeformation)
    {
        Info << "--------------------------------" << nl << endl;
        Info << "    All pistons will NOT be moved with a user-defined absolute displacement." << nl << endl;
    }
}
