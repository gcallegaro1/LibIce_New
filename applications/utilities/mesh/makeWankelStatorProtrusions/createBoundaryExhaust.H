

OFstream wankelEBFile(path/"constant"/"exhaustBoundary");

npOffset += 16;

wankelEBFile << token::TAB << "exhaust" << endl;
wankelEBFile << token::TAB << "{" << endl;
wankelEBFile << token::TAB << token::TAB << "type patch;" << endl;
wankelEBFile << token::TAB << token::TAB << "faces" << endl;
wankelEBFile << token::TAB << token::TAB << "(" << endl;

forAll(blocks, blocki)
{
    wankelEBFile << token::TAB << token::TAB << token::TAB << "(";
    for(label i = 4; i < 8; i++)
    {
        wankelEBFile << blocks[blocki][i] + npOffset << token::SPACE;
    }
    wankelEBFile << ")" << endl;

}


wankelEBFile << token::TAB << token::TAB << ");" << endl;

wankelEBFile << token::TAB << "}" << endl;

//

wankelEBFile << token::TAB << "exhaustInterface" << endl;
wankelEBFile << token::TAB << "{" << endl;
wankelEBFile << token::TAB << token::TAB << "type wall;" << endl;
wankelEBFile << token::TAB << token::TAB << "faces" << endl;
wankelEBFile << token::TAB << token::TAB << "(" << endl;

forAll(blocks, blocki)
{
    wankelEBFile << token::TAB << token::TAB << token::TAB << "(";
    for(label i = 0; i < 4; i++)
    {
        wankelEBFile << blocks[blocki][i] + npOffset << token::SPACE;
    }
    wankelEBFile << ")" << endl;

}


wankelEBFile << token::TAB << token::TAB << ");" << endl;

wankelEBFile << token::TAB << "}" << endl;

//

wankelEBFile << token::TAB << "exhaustWalls" << endl;
wankelEBFile << token::TAB << "{" << endl;
wankelEBFile << token::TAB << token::TAB << "type wall;" << endl;
wankelEBFile << token::TAB << token::TAB << "faces" << endl;
wankelEBFile << token::TAB << token::TAB << "(" << endl;

//for(label blocki = 0; blocki < 4; blocki++)
{

    wankelEBFile << token::TAB << token::TAB << token::TAB << "(";
    wankelEBFile << 0 + npOffset << token::SPACE;
    wankelEBFile << 1 + npOffset << token::SPACE;
    wankelEBFile << 9 + npOffset << token::SPACE;
    wankelEBFile << 8 + npOffset << token::SPACE;
    wankelEBFile << ")" << endl;

    wankelEBFile << token::TAB << token::TAB << token::TAB << "(";
    wankelEBFile << 1 + npOffset << token::SPACE;
    wankelEBFile << 7 + npOffset << token::SPACE;
    wankelEBFile << 15 + npOffset << token::SPACE;
    wankelEBFile << 9 + npOffset << token::SPACE;
    wankelEBFile << ")" << endl;

    wankelEBFile << token::TAB << token::TAB << token::TAB << "(";
    wankelEBFile << 6 + npOffset << token::SPACE;
    wankelEBFile << 7 + npOffset << token::SPACE;
    wankelEBFile << 15 + npOffset << token::SPACE;
    wankelEBFile << 14 + npOffset << token::SPACE;
    wankelEBFile << ")" << endl;

    wankelEBFile << token::TAB << token::TAB << token::TAB << "(";
    wankelEBFile << 0 + npOffset << token::SPACE;
    wankelEBFile << 6 + npOffset << token::SPACE;
    wankelEBFile << 14 + npOffset << token::SPACE;
    wankelEBFile << 8 + npOffset << token::SPACE;
    wankelEBFile << ")" << endl;
}


wankelEBFile << token::TAB << token::TAB << ");" << endl;

wankelEBFile << token::TAB << "}" << endl;
