scalar      SOI2 = 0;
scalar      EOI2 = 0;

if(twoStrokesEngine)
{
    //SOI2
    if(SOI < 360)
    {
        SOI2 = SOI+360;
    }
    else
    {
        SOI2 = SOI-360;
    }
    
    //EOI2
    if(EOI < 360)
    {
        EOI2 = EOI+360;
    }
    else
    {
        EOI2 = EOI-360;
    }
}
