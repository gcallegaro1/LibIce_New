OFstream chargeMotionsZone(path/"chargeMotions"+extensionSets);
Switch writeChargeMotionsData(LibICEOutputSets.lookup("writeChargeMotionsData"));

word linerNameForChargeMotions(runTime.engineDict().lookup("linerName"));

