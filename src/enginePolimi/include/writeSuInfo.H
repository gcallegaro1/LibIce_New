//- Find the cell with minimum/maximum Su
//  and extract the corresponding P, Tu, Eqvr and actualEGR
scalar minSuOut = 0.0;
scalar maxSuOut = 0.0;
scalar PAtMinSuOut = 0.0;
scalar PAtMaxSuOut = 0.0;
scalar TuAtMinSuOut = 0.0;
scalar TuAtMaxSuOut = 0.0;
scalar EqvrAtMinSuOut = 0.0;
scalar EqvrAtMaxSuOut = 0.0;
scalar actualEGRAtMinSuOut = 0.0;
scalar actualEGRAtMaxSuOut = 0.0;

// Find local min and max Su and their cell labels
label minSuCell = 0;
label maxSuCell = 0;
scalar minSuValue = GREAT;
scalar maxSuValue = -GREAT;

bool foundMin = false;
bool foundMax = false;

forAll(Su, celli)
{
    if (Su[celli] < minSuValue)
    {
        minSuValue = Su[celli];
        minSuCell = celli;
        foundMin = true;
    }
    if (Su[celli] > maxSuValue)
    {
        maxSuValue = Su[celli];
        maxSuCell = celli;
        foundMax = true;
    }
}

//- Dummy init for global min and max
SuInfo localMin = {0.0, -1, 0.0, 0.0, 0.0, 0.0};
SuInfo localMax = {0.0, -1, 0.0, 0.0, 0.0, 0.0};

//- If found min and max, set their values, otherwise throw a warning
if (!foundMin)
{
    Pout << "-> No minimum Su found in the field of processor " << Pstream::myProcNo() << ". Check the Su field." << endl;
    localMin.value = GREAT; // neutral value for minOp
}
else
{
    //Pout << "minSuValue = " << minSuValue << " [m/s], p = " << p[minSuCell] << " [Pa], Tu = " << Tu[minSuCell] << " [K], Eqvr = " << Eqvr[minSuCell] << " [-], actualEGR = " << actualEGR[minSuCell] << " [-]" << endl;
    localMin = {minSuValue, minSuCell, p[minSuCell], Tu[minSuCell], Eqvr[minSuCell], actualEGR[minSuCell]};
    //Pout << "localMin: Su = " << localMin.value << " [m/s], p = " << localMin.P << " [Pa], Tu = " << localMin.Tu << " [K], Eqvr = " << localMin.Eqvr << " [-], actualEGR = " << localMin.actualEGR << " [-]" << endl; 
}

if (!foundMax)
{
    Pout << "-> No maximum Su found in the field of processor " << Pstream::myProcNo() << ". Check the Su field." << endl;
    localMax.value = -GREAT; // neutral value for maxOp
}
else
{
    //Pout << "maxSuValue = " << maxSuValue << " [m/s], p = " << p[maxSuCell] << " [Pa], Tu = " << Tu[maxSuCell] << " [K], Eqvr = " << Eqvr[maxSuCell] << " [-], actualEGR = " << actualEGR[maxSuCell] << " [-]" << endl;
    localMax = {maxSuValue, maxSuCell, p[maxSuCell], Tu[maxSuCell], Eqvr[maxSuCell], actualEGR[maxSuCell]};
    //Pout << "localMax: Su = " << localMax.value << " [m/s], p = " << localMax.P << " [Pa], Tu = " << localMax.Tu << " [K], Eqvr = " << localMax.Eqvr << " [-], actualEGR = " << localMax.actualEGR << " [-]" << endl;
}

SuInfo globalMin = localMin;
SuInfo globalMax = localMax;



// Reduce for min
reduce(globalMin.value, minOp<scalar>());

if (localMin.value < (globalMin.value + SMALL))
{
    // If local, set to local values
    globalMin = localMin;
}
else
{
    // If not local, set to dummy values
    globalMin = {globalMin.value, -1, -GREAT, -GREAT, -GREAT, -GREAT};
}

reduce(globalMin.P, maxOp<scalar>());
reduce(globalMin.Tu, maxOp<scalar>());
reduce(globalMin.Eqvr, maxOp<scalar>());
reduce(globalMin.actualEGR, maxOp<scalar>());


// Reduce for max
reduce(globalMax.value, maxOp<scalar>());

if (localMax.value > (globalMax.value - SMALL))
{
    globalMax = localMax;
}
else
{
    globalMax = {globalMax.value, -1, -GREAT, -GREAT, -GREAT, -GREAT};
}
reduce(globalMax.P, maxOp<scalar>());
reduce(globalMax.Tu, maxOp<scalar>());
reduce(globalMax.Eqvr, maxOp<scalar>());
reduce(globalMax.actualEGR, maxOp<scalar>());

// Save
minSuOut = globalMin.value;
maxSuOut = globalMax.value;

PAtMinSuOut = globalMin.P;
PAtMaxSuOut = globalMax.P;
TuAtMinSuOut = globalMin.Tu;
TuAtMaxSuOut = globalMax.Tu;
EqvrAtMinSuOut = globalMin.Eqvr;
EqvrAtMaxSuOut = globalMax.Eqvr;
actualEGRAtMinSuOut = globalMin.actualEGR;
actualEGRAtMaxSuOut = globalMax.actualEGR;


if(Pstream::master() || !Pstream::parRun())
{
    if(initDebugSu)
    {
        //- Initialize debugSu only once
        debugSu << "CA[deg]" << "\t"                //1
            << "min_Su[m/s]" << "\t"                //2
            << "max_Su[m/s]" << "\t"                //3
            << "P_at_min_Su[bar]" << "\t"           //4
            << "P_at_max_Su[bar]" << "\t"           //5
            << "Tu_at_min_Su[K]" << "\t"            //6
            << "Tu_at_max_Su[K]" << "\t"            //7
            << "Eqvr_at_min_Su[-]" << "\t"          //8
            << "Eqvr_at_max_Su[-]" << "\t"          //9
            << "actualEGR_at_min_Su[-]" << "\t"     //10
            << "actualEGR_at_max_Su[-]" << endl;    //11
  
        initDebugSu = false;
    }

    //- Write debugSu
    debugSu << runTime.timeName() << "\t"   //1 - current time
        << minSuOut << "\t"                 //2 - min Su [-]
        << maxSuOut << "\t"                 //3 - max Su [-]
        << PAtMinSuOut/1.0e5 << "\t"        //4 - P at min Su [-]
        << PAtMaxSuOut/1.0e5 << "\t"        //5 - P at max Su [-]
        << TuAtMinSuOut << "\t"             //6 - Tu at min Su [-]
        << TuAtMaxSuOut << "\t"             //7 - Tu at max Su [-]
        << EqvrAtMinSuOut << "\t"           //8 - Eqvr at min Su [-]
        << EqvrAtMaxSuOut << "\t"           //9 - Eqvr at max Su [-]
        << actualEGRAtMinSuOut << "\t"      //10 - actual EGR at min Su [-]
        << actualEGRAtMaxSuOut << endl;     //11 - actual EGR at max Su [-]
}