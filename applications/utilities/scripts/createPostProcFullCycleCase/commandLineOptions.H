// **** All command-line options

timeSelector::addOptions();

argList::addBoolOption
(
    "debug",
    "show additional outputs for debug"
);

argList::addBoolOption
(
    "verbose",
    "show additional outputs"
);

argList::addBoolOption
(
    "writeOnlyCommands",
    "write only the commands, without executing them"
);

argList::addBoolOption
(
    "force",
    "force modifications to all already existing files. "
    "If not specified, only new files will be written."
);

argList::addBoolOption
(
    "copy",
    "copy files instead of creating soft links (when used)"
);

argList::addBoolOption
(
    "hardLinks",
    "use hard links instead of soft links (when used)"
);

argList::addOption
(
    "startTime",
    "scalar",
    "User-defined start-time (CAD) of the post-processing generation "
    "inside each cycle to post-process. "
    "(default = 'cycleStartTime' inside 'system/engineControlDict')"
);

argList::addOption
(
    "endTime",
    "scalar",
    "User-defined end-time (CAD) of the post-processing generation "
    "inside each cycle to post-process. "
    "(default = 'cycleStartTime' + cycleDuration)"
);

argList::addOption
(
    "cycleList",
    "'(0 .. N)'",
    "Ordered label list of user-defined cycles to post-process "
    "(e.g.: '(0 1 3)') "
    "If not specified, information inside 'system/engineControlDict' "
    "will be used."
);

