#include "createFieldsThermo.H" 

volScalarField afRatio = ((1.0 - externalEGR)*composition.Y("O2")*(1.0 +
        .766/.233))/(composition.Y(fuelName)+SMALL);

scalar afStoich =
(n + m/2.0) * (O2.W() + 3.7619 *
N2.W()) / fuel.W();

volScalarField lambda
(
    IOobject
    (
        "lambda",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    (afRatio)/afStoich
);

volScalarField phiEq
(
    IOobject
    (
        "phiEq",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    1.0/(lambda+SMALL)
);

lambda.write();     //-Check if move to "writeFields.H" header to control if write or not
phiEq.write();      //-Check if move to "writeFields.H" header to control if write or not

scalarField lambdaMass(lambdaValues.size(), 0.0);

OFstream lambdaData(path+"/"+runTime.timeName()+"/lambdaMass");
        
//- Create an OFstream for each fieldI to analyze
Info << "Size of fieldsToProcess = " << fieldsToProcess.size() << endl;
List<OFstream*> fieldsToProcessVolume(fieldsToProcess.size());

forAll(fieldsToProcess, fieldI)
{
    //- Occupation of cylinder volume by fieldI sub-intervals
    fieldsToProcessVolume[fieldI] = new OFstream(path+"/"+runTime.timeName()+"/"+fieldsToProcess[fieldI]+"VolExtInCyl");
}

//- 1st part
//if(cylinderZoneID > -1)
{
    scalar fuelTot = 0.0;
    scalar volTot = 0.0;

    forAll(cylinderOutputAddressing, j)
    {
        label celli = cylinderOutputAddressing[j];
        fuelTot += composition.Y(fuelName)[celli]*rho[celli]*mesh.V()[celli];
        volTot += mesh.V()[celli];

        forAll(lambdaMass, i)
        {
            if(i == 0)
            {
                if
                (
                    (
                        lambda[celli]
                        <
                        (
                            lambdaValues[0] + 0.5 *
                            (
                                lambdaValues[1]
                                - lambdaValues[0]
                            )
                        )
                    )
                )
                {
                    lambdaMass[i] += composition.Y(fuelName)[celli] * rho[celli] * mesh.V()[celli];
                }
            }
            else if(i > 0 && i < lambdaValues.size() - 1)
            {
                if
                (
                    (
                        lambda[celli]
                        >=
                        (
                            lambdaValues[i]
                            -
                            0.5
                            *
                            (
                                lambdaValues[i]
                                - lambdaValues[i-1]
                            )
                        )
                    )
                    &&
                    (
                        lambda[celli]
                        <
                        (
                            lambdaValues[i]
                            +
                            0.5
                            *
                            (
                                lambdaValues[i+1]
                                - lambdaValues[i]
                            )
                        )
                    )
                )
                {
                    lambdaMass[i] += composition.Y(fuelName)[celli] * rho[celli] * mesh.V()[celli];
                }

            }
            else
            {
                if
                (
                    (
                        lambda[celli]
                        >=
                        (
                            lambdaValues[i]
                            -
                            0.5
                            *
                            (
                                lambdaValues[i]
                                - lambdaValues[i-1]
                            )
                        )
                    )
                )
                {
                    lambdaMass[i] += composition.Y(fuelName)[celli] * rho[celli] * mesh.V()[celli];
                }

            }
        }
        
        
        //- Calculations on each fieldI to analyze
        forAll(fieldsToProcess, fieldI)
        {

            bool foundFieldInInterval = false;
        
            forAll(fieldsToProcessIntervals[fieldI], intervalI)
            {   

                
                if
                (
                    (
                        fieldsToProcessOutput[fieldI]()[celli]
                        >
                        (fieldsToProcessIntervals[fieldI][intervalI].first()-VSMALL)    //CHECK if OK!
                    )
                    &&
                    (
                        fieldsToProcessOutput[fieldI]()[celli]
                        <
                        fieldsToProcessIntervals[fieldI][intervalI].second()            //CHECK if OK!
                    )
                )
                {
                    fieldsProcessed[fieldI][intervalI] += mesh.V()[celli];
                    foundFieldInInterval = true;
                }
            
            }
            
            /*
            if(!foundFieldInInterval)
            {
                Info << "not found in interval, val = " << fieldsToProcessOutput[fieldI]()[celli] << endl;
            } 
            */
                                
                                
        }
    }

    lambdaMass /= (fuelTot+SMALL);
    
    //- Perform additional options to fieldI calculations
    forAll(fieldsToProcess, fieldI)
    {
        if(normalizeVolField[fieldI])
        {
            fieldsProcessed[fieldI] /= (volTot+SMALL);
        }
    }

    Info << "total fuel = " << fuelTot << endl;
    Info << "total Vol = " << volTot << endl;

    forAll(lambdaMass, i)
    {
        lambdaData <<  lambdaValues[i] << "\t" << lambdaMass[i]  << endl;
    }
    
    
    //- Write on OFstream of each fieldI to analyze
    forAll(fieldsToProcess, fieldI)
    {
        
        forAll(fieldsToProcessIntervals[fieldI], intervalI)
        {
            //- Occupation of cylinder volume by fieldI sub-intervals
            *fieldsToProcessVolume[fieldI] << intervalI+1 << "\t"                                               //- Interval number
                                            << fieldsToProcessIntervals[fieldI][intervalI].first() << "\t"      //- Lower bound of specified interval
                                            << fieldsToProcessIntervals[fieldI][intervalI].second() << "\t"     //- Upper bound of specified interval
                                            << fieldsProcessed[fieldI][intervalI]  << endl;                     //- Occupation of cylinder volume by fieldI
        }
    }

        
}

 // get inhomogeneity

scalar totFuelMass = 0.0;
scalar totAirMass = 0.0;

forAll(tumbleCells, i)
{
    const label& celli = cylinderOutputAddressing[i];
    totFuelMass += rho[celli] * mesh.V()[celli] * composition.Y(fuelName)[celli];
    totAirMass += rho[celli] * mesh.V()[celli] * (1.0 - externalEGR) * composition.Y("O2")[celli] * (1.0 + .766/.233);
}
scalar meanYFuel = totFuelMass / totCylMass;
scalar avgAfRatio = totAirMass / (totFuelMass + SMALL);

Info << "computed fuel mass = " << totFuelMass << endl;
Info << "computed air mass = " << totAirMass << endl;
Info << "computed AF ratio = " << avgAfRatio << endl;

scalar YfuelVar = 0.0;

forAll(tumbleCells, i)
{
    const label& celli = cylinderOutputAddressing[i];
    YfuelVar += ::sqr(meanYFuel - composition.Y(fuelName)[celli]);
}

scalar sigmaih = ::sqrt(avgAfRatio)/ (1.0 + avgAfRatio);
scalar sigma = ::sqrt(YfuelVar/tumbleCells.size());

Info << "computed sigma = " << sigma << endl;
Info << "computed sigmaih = " << sigmaih << endl;

Info << "computed cyl. mass = " <<totCylMass << endl;

scalar ih = 1.0 - sigma/(sigmaih+SMALL);

if(Pstream::master())
{
    inhomog << runTime.timeName() << "\t"
            << avgAfRatio << "\t"
            << avgAfRatio/afStoich << "\t"
            << ih << endl;
}

//- 3rd part
//if(cylinderZoneID > -1)
{

    scalar p_ = 0.0;
    scalar T_ = 0.0;
    scalar V_ = 0.0;
    scalar rho_ = 0.0;
    scalar mass_ = 0.0;
    scalar O2mass_ = 0.0;
    scalar N2mass_ = 0.0;
    scalar Airmass_ = 0.0;
    scalar fuel_mass_ = 0.0;
    scalar air_egr_mass_ = 0.0;
    scalar egr_mass_ = 0.0;

    forAll(cylinderOutputAddressing, j)
    {
        label celli = cylinderOutputAddressing[j];
        p_ += p[celli]*mesh.V()[celli];
        V_ += mesh.V()[celli];
        T_ += T[celli]*mesh.V()[celli];
        mass_ += rho[celli]*mesh.V()[celli];
        O2mass_ += rho[celli]*mesh.V()[celli]* composition.Y("O2")[celli];
        N2mass_ += rho[celli]*mesh.V()[celli]* composition.Y("N2")[celli];
        Airmass_ += rho[celli]*mesh.V()[celli]* composition.Y("O2")[celli] * (1.0 + .766/.233);
        fuel_mass_ += rho[celli]*mesh.V()[celli]* composition.Y(fuelName)[celli];
        air_egr_mass_ += rho[celli]*mesh.V()[celli] - rho[celli]*mesh.V()[celli]* composition.Y(fuelName)[celli];
        egr_mass_ += rho[celli]*mesh.V()[celli] - rho[celli]*mesh.V()[celli]* composition.Y(fuelName)[celli] - rho[celli]*mesh.V()[celli]* composition.Y("O2")[celli] * (1.0 + .766/.233);
    }

    p_ /= V_;
    T_ /= V_;

    Info << "cylinder pressure = " << p_ << endl;
    Info << "cylinder temperature = " << T_ << endl;
    Info << "cylinder mass = " << mass_ << endl;
    Info << "total engine mass = " << fvc::domainIntegrate(rho).value() << endl;
    Info << "cylinder O2 mass = " << O2mass_ << endl;
    Info << "cylinder N2 mass = " << N2mass_ << endl;
    Info << "cylinder air mass = " << Airmass_ << endl;
    Info << "cylinder fuel mass = " << fuel_mass_ << endl;
    Info << "cylinder air + EGR mass = " << air_egr_mass_ << endl;
    Info << "cylinder EGR mass = " << egr_mass_ << endl;

    if(Pstream::master())
    {
        avCyl << runTime.timeName() 
                << "\t" << p_ // 2
                << "\t" << T_ // 3
                << "\t" << mass_ // 4
                << "\t" << fvc::domainIntegrate(rho).value() // 5
                << "\t" << O2mass_  // 6
                << "\t" << N2mass_  // 7
                << "\t" << Airmass_ // 8
                << "\t" << fuel_mass_ // 9
                << "\t" << air_egr_mass_ // 10 
                << "\t" << egr_mass_ << endl; // 11
    }
    
    forAll(thermo.composition().Y(), ns)
    {
        
        Info << "Y " << thermo.composition().Y()[ns].name() << ", mass = " << fvc::domainIntegrate(rho*thermo.composition().Y()[ns]).value() << endl;
        
    }
    

}
