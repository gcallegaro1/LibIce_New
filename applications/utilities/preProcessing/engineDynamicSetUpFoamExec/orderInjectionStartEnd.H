scalar ordSOI = SOI;
scalar ordEOI = EOI;
scalar ordFTime = fTime;

if(ordSOI < EVO)
{
    ordSOI += 720;
}
if(ordEOI < EVO)
{
    ordEOI += 720;
}
if(ordFTime < EVO)
{
    ordFTime += 720;
}
