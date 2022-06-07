volScalarField jetT
(
    IOobject
    (
        "jetT",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    Ydefault
);

fields.add(jetT);


volScalarField bJet
(
    IOobject
    (
        "bJet",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    b
);

fields.add(bJet);

if(!foundPrechamber)
{
    Info << "Prechamber not found:" << endl;  
    
    jetT.writeOpt() = IOobject::NO_WRITE;
    bJet.writeOpt() = IOobject::NO_WRITE;  
    
    Info << "   volScalarField " << jetT.name() << " will not be written" << endl;
    Info << "   volScalarField " << bJet.name() << " will not be written" << endl;
}
else
{
    Info << "Prechamber found:" << endl; 
    
    Info << "   volScalarField " << jetT.name() << " will be written" << endl;
    Info << "   volScalarField " << bJet.name() << " will be written" << endl;
}

