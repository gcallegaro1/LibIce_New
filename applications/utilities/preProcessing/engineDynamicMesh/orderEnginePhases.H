scalar ordIVO = IVO;
scalar ordEVC = EVC;
scalar ordIVC = IVC;
scalar ordFTime = fTime;

if(ordIVO < EVO)
{
    ordIVO += engineCycles.cycleDuration();
}
if(ordEVC < EVO)
{
    ordEVC += engineCycles.cycleDuration();
}
if(ordIVC < EVO)
{
    ordIVC += engineCycles.cycleDuration();
}
if(ordFTime < EVO)
{
    ordFTime += engineCycles.cycleDuration();
}
