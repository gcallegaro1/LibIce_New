
typedef regionModels::flameletCombustionModels::flameletCombustionModel flameletCombustionModelType;

PtrList<autoPtr<flameletCombustionModelType> > flamelets(0);

for(label i = 0; i < nFlamelets; i++)
{

    Info << "*********************************************" << endl;
    Info << "Creating flamelet " << i << endl;

    flamelets.set
    (
        i,
        new autoPtr<flameletCombustionModelType>
        (
            flameletCombustionModelType::New
            (
                mesh,
                p.weightedAverage(mesh.V()).value(),
                0.0,
		        i,
                sdr[i],
                fLibrary          
            )
        )
    );

    Info << "Created flamelet " << i << endl;
    Info << "*********************************************" << endl;
}


