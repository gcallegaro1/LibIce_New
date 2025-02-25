dictionary engineGeometryData(engineSetup.subDict("wankelGeometry"));

scalar thickness(readScalar(engineGeometryData.lookup("thickness")));
scalar rotorRadius(readScalar(engineGeometryData.lookup("rotorRadius")));
scalar eccentricity(readScalar(engineGeometryData.lookup("eccentricity")));
scalar clearance(readScalar(engineGeometryData.lookup("clearance")));

scalar rpm(readScalar(engineGeometryData.lookup("rpm")));

const fileName caseNamePath = fullGeometryCaseName;

if(!test)
{
    
    if(!setOnlySingleChambers)
    {
        Time caseRunTime
        (
            Time::controlDictName,
            args.path(),
            caseNamePath
        );

        IOdictionary engineGeometry
        (
            IOobject
            (
                "engineGeometry",
                caseRunTime.constant(),
                caseRunTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );

        engineGeometry.remove("thickness");
        engineGeometry.add("thickness", dimensionedScalar("thickness", dimLength, thickness));                    
                
        engineGeometry.remove("rotorRadius");
        engineGeometry.add("rotorRadius", dimensionedScalar("rotorRadius", dimLength, rotorRadius));                    

        engineGeometry.remove("eccentricity");
        engineGeometry.add("eccentricity", dimensionedScalar("eccentricity", dimLength, eccentricity));                    

        engineGeometry.remove("clearance");
        engineGeometry.add("clearance", dimensionedScalar("clearance", dimLength, clearance));                    

        engineGeometry.remove("rpm");
        engineGeometry.add("rpm", dimensionedScalar("speed", dimless/dimTime, rpm));                    

        engineGeometry.regIOobject::write();   

    }
    
}

if(!test)
{

    for(label i = 0; i < 3; i++)
    {

        const fileName rotorCaseNamePath = singleChamberCaseNames[i];

        Time caseRunTime
        (
            Time::controlDictName,
            args.path(),
            rotorCaseNamePath
        );

        IOdictionary engineGeometry
        (
            IOobject
            (
                "engineGeometry",
                caseRunTime.constant(),
                caseRunTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );

        engineGeometry.remove("thickness");
        engineGeometry.add("thickness", dimensionedScalar("thickness", dimLength, thickness));                    
                
        engineGeometry.remove("rotorRadius");
        engineGeometry.add("rotorRadius", dimensionedScalar("rotorRadius", dimLength, rotorRadius));                    

        engineGeometry.remove("eccentricity");
        engineGeometry.add("eccentricity", dimensionedScalar("eccentricity", dimLength, eccentricity));                    

        engineGeometry.remove("clearance");
        engineGeometry.add("clearance", dimensionedScalar("clearance", dimLength, clearance));                    

        engineGeometry.remove("rpm");
        engineGeometry.add("rpm", dimensionedScalar("speed", dimless/dimTime, rpm));                    

        engineGeometry.regIOobject::write();   

    }
}
