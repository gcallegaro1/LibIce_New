// **** COMPLETE LIST OF ALL BOUNDARIES

DynamicList<word> allBoundaries(0);

// *** Add INTAKE

// - intakePatches
if(intakePatches.size() > 0)
{
    forAll(intakePatches, listI)
    {
        if(intakePatches[listI].size() > 0)
        {
            forAll(intakePatches[listI], patchI)
            {            
                forAll(allBoundaries, defPatchI)
                {  
                    if(allBoundaries[defPatchI] == intakePatches[listI][patchI])
                    {
                        FatalErrorIn("createFullCycleDicts/readPatchListDict.H")
                            << "The patch called '" << intakePatches[listI][patchI] << "' inside 'patchListDict -> intake' dictionary was already defined. Please change its name." << endl
                                << exit(FatalError);
                    }
                }

                allBoundaries.append(intakePatches[listI][patchI]);
            }
        }
    }
}

// - PFIInjectorsPatches
if(PFIInjectorsPatches.size() > 0)
{
    forAll(PFIInjectorsPatches, injectorI)
    {
        if(PFIInjectorsPatches[injectorI].size() > 0)
        {
            forAll(PFIInjectorsPatches[injectorI], listI)
            {    
                if(PFIInjectorsPatches[injectorI][listI].size() > 0)
                { 
                    forAll(PFIInjectorsPatches[injectorI][listI], patchI)
                    {           
                        forAll(allBoundaries, defPatchI)
                        {
                            if(allBoundaries[defPatchI] == PFIInjectorsPatches[injectorI][listI][patchI])
                            {
                                FatalErrorIn("createFullCycleDicts/readPatchListDict.H")
                                    << "The patch called '" << PFIInjectorsPatches[injectorI][listI][patchI] << "' inside 'patchListDict -> intake' dictionary was already defined. Please change its name." << endl
                                        << exit(FatalError);
                            }
                        }

                        allBoundaries.append(PFIInjectorsPatches[injectorI][listI][patchI]);
                    }
                }
            }
        }
    }
}

// - intakeSeatPatches
if(intakeSeatPatches.size() > 0)
{
    forAll(intakeSeatPatches, listI)
    {
        if(intakeSeatPatches[listI].size() > 0)
        {
            forAll(intakeSeatPatches[listI], patchI)
            {                
                forAll(allBoundaries, defPatchI)
                {
                    if(allBoundaries[defPatchI] == intakeSeatPatches[listI][patchI])
                    {
                        FatalErrorIn("createFullCycleDicts/readPatchListDict.H")
                            << "The patch called '" << intakeSeatPatches[listI][patchI] << "' inside 'patchListDict -> intakeSeat' dictionary was already defined. Please change its name." << endl
                                << exit(FatalError);
                    }
                }

                allBoundaries.append(intakeSeatPatches[listI][patchI]);
            }
        }
    }
}

// - valveIntakePatches
if(valveIntakePatches.size() > 0)
{
    forAll(valveIntakePatches, listI)
    {
        if(valveIntakePatches[listI].size() > 0)
        {
            forAll(valveIntakePatches[listI], patchI)
            {                
                forAll(allBoundaries, defPatchI)
                {
                    if(allBoundaries[defPatchI] == valveIntakePatches[listI][patchI])
                    {
                        FatalErrorIn("createFullCycleDicts/readPatchListDict.H")
                            << "The patch called '" << valveIntakePatches[listI][patchI] << "' inside 'patchListDict -> valveIntake' dictionary was already defined. Please change its name." << endl
                                << exit(FatalError);
                    }
                }

                allBoundaries.append(valveIntakePatches[listI][patchI]);
            }
        }
    }
}


// *** Add EXHAUST

// - exhaustPatches
if(exhaustPatches.size() > 0)
{
    forAll(exhaustPatches, listI)
    {
        if(exhaustPatches[listI].size() > 0)
        {
            forAll(exhaustPatches[listI], patchI)
            {                
                forAll(allBoundaries, defPatchI)
                {
                    if(allBoundaries[defPatchI] == exhaustPatches[listI][patchI])
                    {
                        FatalErrorIn("createFullCycleDicts/readPatchListDict.H")
                            << "The patch called '" << exhaustPatches[listI][patchI] << "' inside 'patchListDict -> exhaust' dictionary was already defined. Please change its name." << endl
                                << exit(FatalError);
                    }
                }

                allBoundaries.append(exhaustPatches[listI][patchI]);
            }
        }
    }
}

// - exhaustSeatPatches
if(exhaustSeatPatches.size() > 0)
{
    forAll(exhaustSeatPatches, listI)
    {
        if(exhaustSeatPatches[listI].size() > 0)
        {
            forAll(exhaustSeatPatches[listI], patchI)
            {                
                forAll(allBoundaries, defPatchI)
                {
                    if(allBoundaries[defPatchI] == exhaustSeatPatches[listI][patchI])
                    {
                        FatalErrorIn("createFullCycleDicts/readPatchListDict.H")
                            << "The patch called '" << exhaustSeatPatches[listI][patchI] << "' inside 'patchListDict -> exhaustSeat' dictionary was already defined. Please change its name." << endl
                                << exit(FatalError);
                    }
                }

                allBoundaries.append(exhaustSeatPatches[listI][patchI]);
            }
        }
    }
}

// - valveExhaustPatches
if(valveExhaustPatches.size() > 0)
{
    forAll(valveExhaustPatches, listI)
    {
        if(valveExhaustPatches[listI].size() > 0)
        {
            forAll(valveExhaustPatches[listI], patchI)
            {                
                forAll(allBoundaries, defPatchI)
                {
                    if(allBoundaries[defPatchI] == valveExhaustPatches[listI][patchI])
                    {
                        FatalErrorIn("createFullCycleDicts/readPatchListDict.H")
                            << "The patch called '" << valveExhaustPatches[listI][patchI] << "' inside 'patchListDict -> valveExhaust' dictionary was already defined. Please change its name." << endl
                                << exit(FatalError);
                    }
                }

                allBoundaries.append(valveExhaustPatches[listI][patchI]);
            }
        }
    }
}


// *** Add IN-CYLINDER

// - cylinderPatches
if(cylinderPatches.size() > 0)
{
    forAll(cylinderPatches, listI)
    {
        if(cylinderPatches[listI].size() > 0)
        {
            forAll(cylinderPatches[listI], patchI)
            {                
                forAll(allBoundaries, defPatchI)
                {
                    if(allBoundaries[defPatchI] == cylinderPatches[listI][patchI])
                    {
                        FatalErrorIn("createFullCycleDicts/readPatchListDict.H")
                            << "The patch called '" << cylinderPatches[listI][patchI] << "' inside 'patchListDict -> cylinder' dictionary was already defined. Please change its name." << endl
                                << exit(FatalError);
                    }
                }

                allBoundaries.append(cylinderPatches[listI][patchI]);
            }
        }
    }
}

// - DirectInjectorsPatches
if(DirectInjectorsPatches.size() > 0)
{
    forAll(DirectInjectorsPatches, injectorI)
    {
        if(DirectInjectorsPatches[injectorI].size() > 0)
        {
            forAll(DirectInjectorsPatches[injectorI], listI)
            {    
                if(DirectInjectorsPatches[injectorI][listI].size() > 0)
                { 
                    forAll(DirectInjectorsPatches[injectorI][listI], patchI)
                    {           
                        forAll(allBoundaries, defPatchI)
                        {
                            if(allBoundaries[defPatchI] == DirectInjectorsPatches[injectorI][listI][patchI])
                            {
                                FatalErrorIn("createFullCycleDicts/readPatchListDict.H")
                                    << "The patch called '" << DirectInjectorsPatches[injectorI][listI][patchI] << "' inside 'patchListDict -> cylinder' dictionary was already defined. Please change its name." << endl
                                        << exit(FatalError);
                            }
                        }

                        allBoundaries.append(DirectInjectorsPatches[injectorI][listI][patchI]);
                    }
                }
            }
        }
    }
}

if(debug)
{
    Info<< "--------------------------------" << endl;
    Info<< "    COMPLETE LIST OF ALL BOUNDARIES: " << endl << nl;
    Info<< "    " << allBoundaries << endl;
}
else
{
    Info<< "--------------------------------" << endl;
    Info<< "    Created COMPLETE LIST OF ALL BOUNDARIES " << endl;
}


