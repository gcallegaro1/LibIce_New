// **** All command-line options

timeSelector::addOptions();

argList::addBoolOption
(
    "debug",
    "show additional outputs for debug"
);

argList::addBoolOption
(
    "silent",
    "hide additional outputs"
);

argList::addBoolOption
(
    "writeOnlyCommands",
    "write only the commands, without executing them"
);

argList::addBoolOption
(
    "forceFirstDecomposition",
    "force case decomposition at start-time. "
    "To enable fields decomposition also when "
    "a mesh-case is restarted in the middle. "
    "(needed only if case was previously reconstructed)"
);

argList::addBoolOption
(
    "onlyMapFieldsAtStartCase",
    "at start-time mesh/meshes, do only the map-fields of final results "
    "(if available) to next case, then start operations afterwards. "
    "If reconstructed end-time results are not available, the case "
    "will be normally simulated. "
    "Useful to map results from last simulated case (the new "
    "startTime) to continue a previously concluded simulation."
);
