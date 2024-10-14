// **** Run changeDictionary
Info<< "---> Running changeDictionary utility" << endl;

cmd = "changeDictionary -case "+caseName;
if(!meshTest)
{
    //- Act on latest mesh ONLY if under mesh testing
    cmd += " -constant";
}
cmd += " -dict system/changeDictionaryDict";
cmd += " > "+caseName+"/changeDictionary.log";
Info << "cmd = " << cmd << endl;
systemc(cmd);
