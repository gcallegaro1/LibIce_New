dimensionedScalar rpm("great", dimless/dimTime, GREAT);
    
if(isA<crankConRod>(runTime))
{
    crankConRod& cCR = static_cast<crankConRod&>(runTimePtr());
    rpm = cCR.rpm();
}
else
{
    rpm.value() = 1.0/6.0;
}

OFstream chargeMotionsZone(path/"chargeMotions"+extensionSets);
Switch writeChargeMotionsData(LibICEOutputSets.lookup("writeChargeMotionsData"));

word linerNameForChargeMotions(runTime.engineDict().lookupOrDefault<word>("linerName", "liner"));

Switch opposedPiston = false;
scalar noConRodRPM = 0.0;

if(LibICEOutputSets.found("opposedPiston"))
{
    opposedPiston = Switch(LibICEOutputSets.lookup("opposedPiston"));    
}

if(!isA<crankConRod>(runTime))
{
    noConRodRPM = readScalar(LibICEOutputSets.lookup("noConRodRPM"));
}

Switch usePistonCenter(false);
scalar pistonCMCx = 0;
scalar pistonCMCy = 0;

if(LibICEOutputSets.found("usePistonCenter"))
{
    usePistonCenter = Switch(LibICEOutputSets.lookup("usePistonCenter"));
    pistonCMCx = readScalar(LibICEOutputSets.lookup("pistonCenterX"));
    pistonCMCy = readScalar(LibICEOutputSets.lookup("pistonCenterY"));
}
