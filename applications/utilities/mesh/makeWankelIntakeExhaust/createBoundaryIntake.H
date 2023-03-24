npOffset = 0;

OFstream wankelIBFile(path/"constant"/"intakeBoundary");

wankelIBFile << token::TAB << "intake" << endl;
wankelIBFile << token::TAB << "{" << endl;
wankelIBFile << token::TAB << token::TAB << "type patch;" << endl;
wankelIBFile << token::TAB << token::TAB << "faces" << endl;
wankelIBFile << token::TAB << token::TAB << "(" << endl;

forAll(blocks, blocki)
{
    wankelIBFile << token::TAB << token::TAB << token::TAB << "(";
    for(label i = 4; i < 8; i++)
    {
        wankelIBFile << blocks[blocki][i] << token::SPACE;
    }
    wankelIBFile << ")" << endl;

}


wankelIBFile << token::TAB << token::TAB << ");" << endl;

wankelIBFile << token::TAB << "}" << endl;

//

wankelIBFile << token::TAB << "intakeInterface" << endl;
wankelIBFile << token::TAB << "{" << endl;
wankelIBFile << token::TAB << token::TAB << "type wall;" << endl;
wankelIBFile << token::TAB << token::TAB << "faces" << endl;
wankelIBFile << token::TAB << token::TAB << "(" << endl;

forAll(blocks, blocki)
{
    wankelIBFile << token::TAB << token::TAB << token::TAB << "(";
    for(label i = 0; i < 4; i++)
    {
        wankelIBFile << blocks[blocki][i] << token::SPACE;
    }
    wankelIBFile << ")" << endl;

}


wankelIBFile << token::TAB << token::TAB << ");" << endl;

wankelIBFile << token::TAB << "}" << endl;

//

wankelIBFile << token::TAB << "intakeWalls" << endl;
wankelIBFile << token::TAB << "{" << endl;
wankelIBFile << token::TAB << token::TAB << "type wall;" << endl;
wankelIBFile << token::TAB << token::TAB << "faces" << endl;
wankelIBFile << token::TAB << token::TAB << "(" << endl;

//for(label blocki = 0; blocki < 4; blocki++)
{

    wankelIBFile << token::TAB << token::TAB << token::TAB << "(";
    wankelIBFile << 0  << token::SPACE;
    wankelIBFile << 1 << token::SPACE;
    wankelIBFile << 9 << token::SPACE;
    wankelIBFile << 8 << token::SPACE;
    wankelIBFile << ")" << endl;

    wankelIBFile << token::TAB << token::TAB << token::TAB << "(";
    wankelIBFile << 1 << token::SPACE;
    wankelIBFile << 7 << token::SPACE;
    wankelIBFile << 15 << token::SPACE;
    wankelIBFile << 9 << token::SPACE;
    wankelIBFile << ")" << endl;

    wankelIBFile << token::TAB << token::TAB << token::TAB << "(";
    wankelIBFile << 6  << token::SPACE;
    wankelIBFile << 7 << token::SPACE;
    wankelIBFile << 15 << token::SPACE;
    wankelIBFile << 14 << token::SPACE;
    wankelIBFile << ")" << endl;

    wankelIBFile << token::TAB << token::TAB << token::TAB << "(";
    wankelIBFile << 0  << token::SPACE;
    wankelIBFile << 6 << token::SPACE;
    wankelIBFile << 14 << token::SPACE;
    wankelIBFile << 8 << token::SPACE;
    wankelIBFile << ")" << endl;
}


wankelIBFile << token::TAB << token::TAB << ");" << endl;

wankelIBFile << token::TAB << "}" << endl;
