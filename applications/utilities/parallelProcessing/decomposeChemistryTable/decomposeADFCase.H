/*

        const fileName ADFCasePath = ADFCaseName;

        Time ADFrunTime
        (
            Time::controlDictName,
            args.rootPath(),
            ADFCasePath
        );

        Info << "ADF case name is " << ADFrunTime.caseName() << endl;
        Info << "case name is " << runTime.caseName() << endl;

        #include "createSingleCellMeshADF.H"

        IOdictionary tableGenDict
        (
            IOobject
            (
                "chemistryTableProperties",
                ADFrunTime.constant(),
                ADFMesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );
*/

        List<fileName> procDirectories(nSubDomains);

        for(label i = 0; i < nSubDomains; i++)
        {
            fileName procDir(ADFrunTime.rootPath()/ADFrunTime.caseName()+"-"+Foam::name(i));
            rmDir(procDir);
        }

        wordList parCaseNames(nSubDomains);

        for(label i = 0; i < nSubDomains; i++)
        {
            fileName procDir(ADFrunTime.rootPath()/ADFrunTime.caseName()+"-"+Foam::name(i));
            parCaseNames[i] = (ADFrunTime.caseName())+"-"+Foam::name(i);
            procDirectories[i] = procDir;
            mkDir(procDir);
            fileName constDir(ADFrunTime.rootPath()/ADFrunTime.caseName()/"constant");
            fileName systDir(ADFrunTime.rootPath()/ADFrunTime.caseName()/"system");
            fileName startDir(ADFrunTime.rootPath()/ADFrunTime.caseName()/"0");
            cp(constDir, procDir);
            cp(systDir, procDir);
            cp(startDir, procDir);
        }

        word tableName = tableGenDict.lookup("tableName");
        word ADFTableName = tableGenDict.lookup("ADFTableName");

        wordList parTableNames(nSubDomains);
        wordList parADFTableNames(nSubDomains);

        for(label ip = 0; ip < nPressureLevels; ip++)
        {
            for(label it = 0; it < nTemperatureLevels; it++)
            {

                fileName procFile(procDirectories[curProcIndexADF]);

                fileName rootDirProc(ADFrunTime.rootPath());

                Time ADFrunTimeProc
                (
                    Time::controlDictName,
                    rootDirProc,
                    procFile
                );

                #include "createSingleCellMeshADFProc.H"

                IOdictionary tableGenDict
                (
                    IOobject
                    (
                        "chemistryTableProperties",
                        procADFMesh.time().constant(),
                        procADFMesh,
                        IOobject::MUST_READ
                    )
                );


                parTableNames[curProcIndexADF] = tableName+"-"+Foam::name(curProcIndexADF);
                parADFTableNames[curProcIndexADF] = ADFTableName+"-"+Foam::name(curProcIndexADF);

                tableGenDict.remove("ADFTableName");
                tableGenDict.add("ADFTableName", parADFTableNames[curProcIndexADF]);

                if(!onePSRTable)
                {
                    tableGenDict.remove("tableName");
                    tableGenDict.add("tableName", parTableNames[curProcIndexADF]);
                }

                tableGenDict.remove("tValues");
                tableGenDict.remove("pValues");

                tableGenDict.add("nPValues", pIntervalsInSubDomains[ip].size());
                tableGenDict.add("nTValues", tIntervalsInSubDomains[it].size());

                forAll(tIntervalsInSubDomains[it], tii)
                {
                    word entry = "tValue"+Foam::name(tii);
                    tableGenDict.remove(entry);
                    tableGenDict.add(entry, tIntervalsInSubDomains[it][tii]);
                }

                forAll(pIntervalsInSubDomains[ip], pii)
                {
                    word entry = "pValue"+Foam::name(pii);
                    tableGenDict.remove(entry);
                    tableGenDict.add(entry, pIntervalsInSubDomains[ip][pii]);
                }



                tableGenDict.regIOobject::write();
                curProcIndexADF++;

            }
        }

        word tableGeneratorName = decomposeTableDict.lookup("ADFtableGeneratorName");
        Switch includeSegregation(false);

        Switch purgeTables(decomposeTableDict.lookup("purgeTables"));

        {
            fileName parallelTabGen(args.rootPath()/"parallelGenerator." + ADFrunTime.caseName());
            OFstream parallelTabGenFile(parallelTabGen);
            for(label i = 0; i < nSubDomains; i++)
            {

                parallelTabGenFile << tableGeneratorName;
                parallelTabGenFile << " -case ";
                parallelTabGenFile << parCaseNames[i];
                parallelTabGenFile << " >";
                parallelTabGenFile <<  parCaseNames[i];
                parallelTabGenFile << ".log.gen &" << endl;

            }
            string cmd = "chmod 755 " + args.rootPath()/"parallelGenerator." + ADFrunTime.caseName();
            system(cmd);
        }

        if(purgeTables)
        {
            fileName parallelTabPurge(args.rootPath()/"purge." + ADFrunTime.caseName());
            OFstream parallelTabPurgeFile(parallelTabPurge);
            for(label i = 0; i < nSubDomains; i++)
            {

                parallelTabPurgeFile << "rm -rf ";
                parallelTabPurgeFile << parCaseNames[i];
                parallelTabPurgeFile << ".log.gen" << endl;

                parallelTabPurgeFile << "rm -rf ";
                parallelTabPurgeFile << parCaseNames[i];
                parallelTabPurgeFile << ".log.seg" << endl;

                parallelTabPurgeFile << "rm -rf ";
                parallelTabPurgeFile << parCaseNames[i] << endl;

                parallelTabPurgeFile << "rm -rf ";
                parallelTabPurgeFile << parADFTableNames[i] << endl;

            }
            string cmd = "chmod 755 " + args.rootPath()/"purge." + ADFrunTime.caseName();
            system(cmd);

        }


        {

            fileName masterDir(fileName(tableGenDict.lookup("masterDir")).expand());
            word tableName(tableGenDict.lookup("tableName"));
            word ADFTableName(tableGenDict.lookup("ADFTableName"));

//            fileName tablePath(fileName(masterDir/tableName));
//            mkDir(tablePath);

            fileName ADFTablePath(fileName(masterDir/ADFTableName));

            mkDir(ADFTablePath);

            string cmd = "cp -r " + parCaseNames[0] + "/system " + tableName ;

            system(cmd);

            IOdictionary decomposeTableDict
            (
                IOobject
                (
                    "decomposer",
                    ADFrunTime.system(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                )
            );

            decomposeTableDict.add("numberOfSubDomains", nSubDomains);
            decomposeTableDict.add("tableNames",  parADFTableNames);

            decomposeTableDict.add("reconstructSegregated",  includeSegregation);
            if(tableGeneratorName == "generateDefinedPSRTableNOx")
            {
                decomposeTableDict.add("includeNOx",  "true");
            }
            else
            {
                decomposeTableDict.add("includeNOx",  "false");
            }

            if(nPressureLevels > 1)
            {
                decomposeTableDict.add("decomposeP",  "true");
            }
            else
            {
                decomposeTableDict.add("decomposeP",  "false");
            }

            if(nTemperatureLevels > 1)
            {
                decomposeTableDict.add("decomposeT",  "true");
            }
            else
            {
                decomposeTableDict.add("decomposeT",  "false");
            }
            decomposeTableDict.add("decomposeZ",  "off");
            decomposeTableDict.add("decomposedFields",  scalarField());

            decomposeTableDict.add("nPressureLevels",  nPressureLevels);
            decomposeTableDict.add("nTemperatureLevels",  nTemperatureLevels);

            OFstream dataStream(ADFTablePath/"decomposeTableDict");
            decomposeTableDict.writeData(dataStream);

        }


