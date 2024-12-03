// **** Define command-line options

const bool debug  = args.optionFound("debug");
const bool silent  = args.optionFound("silent");
const bool verbose  = !silent;
const bool writeOnlyCommands  = args.optionFound("writeOnlyCommands");
const bool forceFirstDecomposition  = args.optionFound("forceFirstDecomposition");
const bool onlyMapFieldsAtStartCase  = args.optionFound("onlyMapFieldsAtStartCase");
