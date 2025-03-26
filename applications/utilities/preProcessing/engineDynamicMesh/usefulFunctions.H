int systemc
(
    const std::string& command, 
    bool funcDebug = false, 
    bool writeOnly = false, 
    bool skipProcError = false
)
{
    if(funcDebug)
    {
        Info << "cmd = " << command;
    }
    
    if(writeOnly)
    {
        return 1;
    }

    int res = -1;

    res = system(command);
    
    if(!skipProcError)
    {
        //- Check if error in command. If yes, stop the process.
        label foundCommandError = res;
        if(foundCommandError != 0)
        {
            FatalErrorIn("engineDynamicMesh/usefulFunctions.H") << endl
                    << "Error, process aborted at "
                    << command << " command." << endl
                    << exit(FatalError);
        }
    }

    return res;
}




bool emptyFile(std::ifstream& pFile)
{
    return pFile.peek() == std::ifstream::traits_type::eof();
}




bool identicalFiles(word filePathA, word filePathB, word basicFolderPath, bool funcDebug=false)
{
    //- Run "diff" command and print the output on a file
    string cmd = "diff "+filePathA;
    cmd += " "+filePathB;
    cmd += " > "+basicFolderPath+"/filesDiff";
    if(funcDebug)
    {
        Info << "cmd = " << cmd << endl;
    }
    //- Skip process error when running the command
    //  as when there are differences among files
    //  the command raises an error!
    systemc(cmd, funcDebug, false, true);
      
    //- Open the file and check if no differences are detected
    std::ifstream fileOut(basicFolderPath+"/filesDiff");
    bool isEmptyFile = emptyFile(fileOut);
    
    if(isEmptyFile)
    {
        Info << "---> Compared files are identical!" << endl;
    }
    else
    {
        Info << "---> Compared files are different!" << endl;
    }
    
    //- Remove the written output file
    cmd = "rm -rf "+basicFolderPath+"/filesDiff";
    if(funcDebug)
    {
        Info << "cmd = " << cmd << endl;
    }
    systemc(cmd);
    
    return isEmptyFile;
}




bool fileExist
(   
    string fileName,
    bool verbose=true
)
{   
    struct stat   buffer;
    
    if(verbose)
    {
        Info << "fileName str = " << fileName.c_str() << endl;
    }
    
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




scalar degToRad(const scalar deg) 
{
    return constant::mathematical::pi*deg/180.0;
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




void setEntryToDict
(
    const fileName& fileToEditPath,
    const fileName& entryToEdit,
    const fileName& newEntry,
    const bool& test=false,
    bool funcDebug=false
)
{   
    string setEntry = "foamDictionary ";
    setEntry += fileToEditPath;
    setEntry += " -entry \""+entryToEdit+"\"";
    setEntry += " -set \""+newEntry+"\"";
    
    if (!funcDebug)
    {
        setEntry += " > log.setEntryToDict";
    }
    
    Info << "cmd = " << setEntry << endl;
    systemc(setEntry, funcDebug, test);

    if (!funcDebug)
    {
        string cleanLog = "rm -rf log.setEntryToDict";
        Info << "cmd = " << cleanLog << endl;
        systemc(cleanLog, funcDebug, test);
    }
    
	return;    
}




void removeEntryFromDict
(
    const fileName& fileToEditPath,
    const fileName& entryToEdit,
    const bool& test=false,
    bool funcDebug=false
)
{   
    string removeEntry = "foamDictionary ";
    removeEntry += fileToEditPath;
    removeEntry += " -entry \""+entryToEdit+"\"";
    removeEntry += " -remove";
    
    if (!funcDebug)
    {
        removeEntry += " > log.removeEntryFromDict";
    }
    
    Info << "cmd = " << removeEntry << endl;
    systemc(removeEntry, funcDebug, test);

    if (!funcDebug)
    {
        string cleanLog = "rm -rf log.removeEntryFromDict";
        Info << "cmd = " << cleanLog << endl;
        systemc(cleanLog, funcDebug, test);
    }
    
	return;    
}


