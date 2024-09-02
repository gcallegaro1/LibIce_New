//-- Create patchNameForNormal list

//-- First 3 elements to move: 0=intake valve; 1=exhaustValve; 2=piston.
//   Then, all other additional generic moving components.

/*
//- Intake valve
patchNameForNormal.set
(
    0,
    new word
    (
        createEngineSTLDict.subDict("intakeValves").
            lookup("calculateSurfaceNormals")
    )
);

//- Exhaust valve
patchNameForNormal.set
(
    1,
    new word
    (
        createEngineSTLDict.subDict("exhaustValves")
            .lookup("calculateSurfaceNormals")
    )
);

//- Piston
patchNameForNormal.set
(
    2,
    new word
    (
        createEngineSTLDict.lookup("cylCrossSect")
    )
);
*/

//- Intake valve - (curSize = 0)
label curSize = patchNameForNormal.size();
patchNameForNormal.setSize(curSize+1);

patchNameForNormal.set
(
    curSize,
    new word
    (
        createEngineSTLDict.subDict("intakeValves").lookup("calculateSurfaceNormals")
    )
);


//- Exhaust valve - (curSize = 1)
curSize = patchNameForNormal.size();
patchNameForNormal.setSize(curSize+1);

patchNameForNormal.set
(
    curSize,
    new word
    (
        createEngineSTLDict.subDict("exhaustValves").lookup("calculateSurfaceNormals")
    )
);


//- Piston - (curSize = 2)
curSize = patchNameForNormal.size();
patchNameForNormal.setSize(curSize+1);

patchNameForNormal.set
(
    curSize,
    new word
    (
        createEngineSTLDict.lookup("cylCrossSect")
    )
);


forAll(componentsPatchNameForNormal, itemI)
{
    //- Generic moving component i-th (from curSize = 3, on)
    curSize = patchNameForNormal.size();
    patchNameForNormal.setSize(curSize+1);
    
    patchNameForNormal.set
    (
        curSize,
        new word
        (
            componentsPatchNameForNormal[itemI]
        )
    );
}

// TO REMOVE!
Info << "Ordered list of patches to calculate the moving axis, as normal direction: " 
     << patchNameForNormal << endl;




//-- Create patchesToMove list

//-- First 3 elements to move: 0=intake valve; 1=exhaustValve; 2=piston.
//   Then, all other additional generic moving components.

/*
//- Intake valve
patchesToMove.set
(
    0,
    new wordList
    (
        createEngineSTLDict.subDict("intakeValves").lookup("patchesToMove")
    )
);

//- Exhaust valve
patchesToMove.set
(
    1,
    new wordList
    (
        createEngineSTLDict.subDict("exhaustValves").lookup("patchesToMove")
    )
);

//- Piston
patchesToMove.set
(
    2,
    new wordList
    (
        createEngineSTLDict.subDict("piston").lookup("patchesToMove")
    )
);
*/

//- Intake valve - (curSize = 0)
curSize = patchesToMove.size();
patchesToMove.setSize(curSize+1);

patchesToMove.set
(
    curSize,
    new wordList
    (
        createEngineSTLDict.subDict("intakeValves").lookup("patchesToMove")
    )
);


//- Exhaust valve - (curSize = 1)
curSize = patchesToMove.size();
patchesToMove.setSize(curSize+1);

patchesToMove.set
(
    curSize,
    new wordList
    (
        createEngineSTLDict.subDict("exhaustValves").lookup("patchesToMove")
    )
);


//- Piston - (curSize = 2)
curSize = patchesToMove.size();
patchesToMove.setSize(curSize+1);

patchesToMove.set
(
    curSize,
    new wordList
    (
        createEngineSTLDict.subDict("piston").lookup("patchesToMove")
    )
);


forAll(componentsPatchesToMove, itemI)
{
    //- Generic moving component i-th (from curSize = 3, on)
    curSize = patchesToMove.size();
    patchesToMove.setSize(curSize+1);
    
    patchesToMove.set
    (
        curSize,
        new wordList
        (
            componentsPatchesToMove[itemI]
        )
    );
}

// TO REMOVE!
Info << "Ordered list of patches to move lists for each component: " 
     << patchesToMove << endl;
     



//-- Create userValveNormal list

//-- First 2 elements to move: 0=intake valve; 1=exhaustValve.
//   Then, all other additional generic moving components.

/*
//- Intake valve
userValveNormal.set
(
    0,
    new vector
    (
        createEngineSTLDict.subDict("intakeValves").
            lookup("userDefinedAxis")
    )
);

//- Exhaust valve
userValveNormal.set
(
    1,
    new vector
    (
        createEngineSTLDict.subDict("exhaustValves")
            .lookup("userDefinedAxis")
    )
);
*/

//- Intake valve - (curSize = 0)
curSize = userValveNormal.size();
userValveNormal.setSize(curSize+1);

userValveNormal.set
(
    curSize,
    new vector
    (
        createEngineSTLDict.subDict("intakeValves").lookupOrDefault<vector>("userDefinedAxis",vector::zero)
    )
);


//- Exhaust valve - (curSize = 1)
curSize = userValveNormal.size();
userValveNormal.setSize(curSize+1);

userValveNormal.set
(
    curSize,
    new vector
    (
        createEngineSTLDict.subDict("exhaustValves").lookupOrDefault<vector>("userDefinedAxis",vector::zero)
    )
);


forAll(componentsUserDefAxis, itemI)
{
    //- Generic moving component i-th (from curSize = 2, on)
    curSize = userValveNormal.size();
    userValveNormal.setSize(curSize+1);
    
    userValveNormal.set
    (
        curSize,
        new vector
        (
            componentsUserDefAxis[itemI]
        )
    );
}

// TO REMOVE!
//Info << "Ordered list of user-defined moving axis, as normal direction: " 
//     << userValveNormal << endl;


