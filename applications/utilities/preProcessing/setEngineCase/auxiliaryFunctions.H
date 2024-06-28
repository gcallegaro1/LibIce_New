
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

label runCommand(const string& cmd, const bool& test, const bool& endScript=true)
{

    if(test)
    {

        Info << "TEST running " << cmd << endl;
        return 0;

    }
    else
    {

        Info << "Running " << cmd << endl;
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

