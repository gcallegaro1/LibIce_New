scalar ordSOI = SOI;
scalar ordEOI = EOI;
scalar ordFTime = fTime;

if(ordSOI < EVO)
{
    ordSOI += engineCycles.cycleDuration();
}
if(ordEOI < EVO)
{
    ordEOI += engineCycles.cycleDuration();
}
if(ordFTime < EVO)
{
    ordFTime += engineCycles.cycleDuration();
}
