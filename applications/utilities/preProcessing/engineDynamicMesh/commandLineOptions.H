// **** All command-line options (especially for meshTest)

argList::addBoolOption
(
    "debug",
    "show additional outputs for debug"
);

argList::addBoolOption
(
    "writeOnlyCommands",
    "write only the commands, without executing them"
);

argList::addBoolOption
(
    "meshTest",
    "create a caseX and set its dictionaries to test the mesh generation "
    "at the desired X crank angle"
);
    
argList::addBoolOption
(
    "topoSetTest",
    "check the topological sets after the mesh generation "
    "(available only under 'meshTest' mode)"
);

argList::addBoolOption
(
    "changeDictCreatePatchTest",
    "check the change dictionary operation and "
    "the merge of boundary patches after the mesh generation "
    "(available only under 'meshTest' mode)"
);

argList::addOption
(
    "crankAngleList",
    "'(angle1 .. angleN)'",
    "List of desired values of crank angles [deg] to test the mesh generation "
    "(e.g.: '(124 137.1 452.7)')"
    "(available only under 'meshTest' mode)"
);

argList::addBoolOption
(
    "testMeshMotion",
    "check the mesh motion after the mesh generation process "
    "(available only under 'meshTest' mode)"
);

argList::addOption
(
    "deltaTheta",
    "scalar",
    "time-step (CAD) for mesh motion test "
    "(available only under 'meshTest' mode - default = 0.1 CAD)"
);

argList::addOption
(
    "durationToTest",
    "scalar",
    "angular interval (CAD) of maximum mesh deformation during mesh motion test "
    "(available only under 'meshTest' mode - default = 10 CAD)"
);

argList::addBoolOption
(
    "createBafflesTest",
    "check the generation of ACMI patches after the mesh generation process  "
    "(available only under 'meshTest' mode with ports)"
);

argList::addBoolOption
(
    "verbose",
    "print additional outputs"
);

