scalar ordIVO = IVO;
scalar ordEVC = EVC;
scalar ordIVC = IVC;
scalar ordFTime = fTime;

if(ordIVO < EVO)
{
    ordIVO += 720;
}
if(ordEVC < EVO)
{
    ordEVC += 720;
}
if(ordIVC < EVO)
{
    ordIVC += 720;
}
if(ordFTime < EVO)
{
    ordFTime += 720;
}
