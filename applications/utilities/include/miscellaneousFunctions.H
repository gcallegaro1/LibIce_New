// * * * Miscellanueous functions for operations inside applications * * * * //


//- Run a command on the system terminal
int systemc(const std::string& command, bool funcDebug=false, bool writeOnly = false)
{
    if(funcDebug)
    {
        Info<< "    cmd: " << command << endl;
    }
    
    if(writeOnly)
    {
        return 1;
    }

    int res = -1;

    res = system(command);

    return res;
}



//- Round a scalar to the i-th place after comma, with i = placesAfterComma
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



//- Check if a file exists.
//  "fileName" is the file path, starting from the position where
//  the utility is run.
bool fileExist(string fileName)
{   
    struct stat   buffer;
    
    //Info << "fileName = " << fileName << endl;
    //Info << "fileName str = " << fileName.c_str() << endl;
    
    return (stat (fileName.c_str(), &buffer) == 0);
}



//- Check if a directory exists.
//  "dirName" is the directory path, starting from the position where
//  the utility is run.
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



//- Check if a file is empty
bool emptyFile(std::ifstream& pFile)
{
    return pFile.peek() == std::ifstream::traits_type::eof();
}



//- Check if two files are identical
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
    systemc(cmd);
      
    //- Open the file and check if no differences are detected
    std::ifstream fileOut(basicFolderPath+"/filesDiff");
    bool isEmptyFile = emptyFile(fileOut);
    
    if(isEmptyFile)
    {
        Info << "    ---> Compared files are identical!" << nl << endl;
    }
    else
    {
        Info << "    ---> Compared files are different!" << nl << endl;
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


