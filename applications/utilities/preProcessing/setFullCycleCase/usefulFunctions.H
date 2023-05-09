bool fileExist(string fileName)
{
    
    struct stat   buffer;
    
    //Info << "fileName = " << fileName << endl;
    Info << "fileName str = " << fileName.c_str() << endl;
    
    return (stat (fileName.c_str(), &buffer) == 0);


}

bool dirExist(word dirName)
{
    struct stat statbuf;

    string dirNameString(dirName);

    if (stat(dirNameString.c_str(), &statbuf) != -1)
    {
        if (S_ISDIR(statbuf.st_mode))
        {
            return true;
        }
        else
        {
            return false;
        }
    }
    else
    {
        return false;
    }

    return true;
}

label runCommand(const string& cmd, const bool& test, const bool& infoEnabled=true, const bool& endScript=true)
{
    if(test)
    {

        Info << "    TEST running " << cmd << endl;
        return 0;

    }
    else
    {
        if(infoEnabled)
        {
            Info << "    Running " << cmd << endl;
        }
        
        label kk = system(cmd);

        if(endScript && kk != 0)
        {
            Foam::FatalError << "Error running\n" << cmd << "\nAborted" << Foam::abort(Foam::FatalError) << endl;
        }

        return kk;

    }
}

scalar degToRad(const scalar deg) 
{
    return constant::mathematical::pi*deg/180.0;
}

scalar pistonPosition
(
    scalar theta,
    scalar stroke,
    scalar conRodLength,
    scalar pinOffset
) 
{

    scalar lambda = stroke/2.0/conRodLength;
    scalar delta = pinOffset/conRodLength;
    
    return
    (        
        (
            stroke/2.0
            *
            (
                (1.0 + 1.0/lambda)
                *
                ::sqrt
                (
                    1.0 - sqr
                        (
                            delta
                            /
                            (1.0 + lambda)
                        )
                )
                -
                ::cos
                (
                    degToRad(theta)
                )
                - (1.0 / lambda)
                *
                ::sqrt
                (
                    1.0
                    -
                    sqr
                    (
                        lambda*::sin(degToRad(theta))
                        -delta
                    )
                )
            )
        )
     );

}


scalar roundScalar(scalar x, label placesAfterComma, bool funcDebug=false)
{
    scalar multiplier = ::pow(10.0, placesAfterComma);

    scalar y = round(x * multiplier) / multiplier;

    if(funcDebug)
    {
        Info<< "--------------------------------" << endl;
        Info<< "    Scalar: " << x << endl;
        Info<< "    Rounded to " << placesAfterComma << " places after comma to" << endl;
        Info<< "    Scalar: " << y << endl;
        Info<< "--------------------------------" << endl;
    }
            
    return y;
}




void writePlainDict
(
    const fileName& dictFileName,
    const dictionary& dict,
    bool funcDebug=false
)
{  
    OFstream    dictOutFile(dictFileName);
    dict.write(dictOutFile, false);
    
    if (funcDebug)
    {
        Info<< "    Writing plain dictionary " << dict.name() << " to file " << dictFileName << endl;
    }
    
	return;    
}




void deleteFile
(
    const fileName& fileName,
    const bool& test,
    bool funcDebug=false
)
{  
    string cleanFile = "rm -rf "+fileName;
    label iRunClean = runCommand(cleanFile, test, funcDebug); 

	return;    
}




void setEntryFromDict
(
    const fileName& fileToEditPath,
    const fileName& entryToEditPathDotted,
    const fileName& dictToReadPath,
    const bool& test,
    bool funcDebug=false
)
{   
    string setEntry = "foamDictionary ";
    setEntry += fileToEditPath;
    setEntry += " -entry \""+entryToEditPathDotted+"\"";
    setEntry += " -dict";
    setEntry += " -set "+dictToReadPath;
    
    if (!funcDebug)
    {
        setEntry += " > log.setEntryFromDict";
    }
       
    label iRunSetEntry = runCommand(setEntry, test, funcDebug);    

    if (!funcDebug)
    {
        string cleanLog = "rm -rf log.setEntryFromDict";
        label iRunClean = runCommand(cleanLog, test, false); 
    }
    
	return;    
}




void removeEntryFromDict
(
    const fileName& fileToEditPath,
    const fileName& entryToEditPathDotted,
    const bool& test,
    bool funcDebug=false
)
{   
    string removeEntry = "foamDictionary ";
    removeEntry += fileToEditPath;
    removeEntry += " -entry \""+entryToEditPathDotted+"\"";
    removeEntry += " -remove";
    
    if (!funcDebug)
    {
        removeEntry += " > log.removeEntryFromDict";
    }
       
    label iRunRemoveEntry = runCommand(removeEntry, test, funcDebug);    

    if (!funcDebug)
    {
        string cleanLog = "rm -rf log.removeEntryFromDict";
        label iRunClean = runCommand(cleanLog, test, false); 
    }
    
	return;    
}


