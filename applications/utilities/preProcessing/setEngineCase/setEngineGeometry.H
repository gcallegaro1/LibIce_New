        const fileName caseNamePath = caseName;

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

        dictionary engineGeometryDict(engineSetup.subDict("engineGeometryData"));
    
        scalar bore(readScalar(engineGeometryDict.lookup("bore")));

        {
            engineGeometry.remove("bore");
            engineGeometry.add("bore", dimensionedScalar("bore", dimLength, bore));                    
        }
        
        scalar stroke(readScalar(engineGeometryDict.lookup("stroke")));

        {
            engineGeometry.remove("stroke");
            engineGeometry.add("stroke", dimensionedScalar("stroke", dimLength, stroke));                    
        }

        scalar conRodLength(readScalar(engineGeometryDict.lookup("conRodLength")));

        {
            engineGeometry.remove("conRodLength");
            engineGeometry.add("conRodLength", dimensionedScalar("conRodLength", dimLength, conRodLength));                    
        }

        scalar pinLength = 0; 

        if(engineGeometryDict.found("pinOffset"))
        {
            pinLength = readScalar(engineGeometryDict.lookup("pinOffset"));
            engineGeometry.remove("pinOffset");
            engineGeometry.add("pinOffset", dimensionedScalar("pinOffset", dimLength, pinLength));                    
        }
            
        scalar speed(readScalar(engineGeometryDict.lookup("speedRPM")));
        
        {
            engineGeometry.remove("rpm");
            engineGeometry.add("rpm", dimensionedScalar("speed", dimless/dimTime, speed));                    
        }


        scalar swirlRatio(readScalar(engineGeometryDict.lookup("swirlRPMRatio")));

        {
            engineGeometry.remove("swirlRPMRatio");
            engineGeometry.add("swirlRPMRatio", dimensionedScalar("swirlRPMRatio", dimless, swirlRatio));                    
        }

        scalar swirlProfile(readScalar(engineGeometryDict.lookup("swirlProfile")));

        {
            engineGeometry.remove("swirlProfile");
            engineGeometry.add("swirlProfile", dimensionedScalar("swirlProfile", dimless, swirlProfile));                    
        }

        vector swirlAxis(engineGeometryDict.lookup("swirlAxis"));

        {
            engineGeometry.remove("swirlAxis");
            engineGeometry.add("swirlAxis", swirlAxis);                    
        }

        vector swirlCenter(engineGeometryDict.lookup("swirlCenter"));

        {
            engineGeometry.remove("swirlCenter");
            engineGeometry.add("swirlCenter", swirlCenter);                    
        }

        scalar uprimeUpRatio(readScalar(engineGeometryDict.lookup("uprimeUpRatio")));

        {
            engineGeometry.remove("Cup");
            engineGeometry.add("Cup", uprimeUpRatio);                    
        }

        scalar lintBoreRatio(readScalar(engineGeometryDict.lookup("lintBoreRatio")));                    
        {
            engineGeometry.remove("CL");
            engineGeometry.add("CL", lintBoreRatio);                    
        }

        engineGeometry.regIOobject::write();   
        
             
