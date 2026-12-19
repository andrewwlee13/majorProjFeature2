#include "danimalh.h"

// goal: rn is to make an enzyme parent class -> done!
// goal: create an mInCytosol bool variable. Binding will call pullFromCytosol(), but unbinding will not call this, there will be a seperate function. This way e1.f() can take m1-S and e2.f() will have to resepect that, but when e1.f() unbinds m1-I, e2.f() can't immediatley take it within the same time step, now this may not may seem like an unecessary waiting period in real time / computational time, but in simulation time this is reasonable

void Molecule::f(){
    // if(mBound == false){return;}
    if(mSpecies == "S")
        {mSpecies = "I";}

    else if(mSpecies == "I")
        {mSpecies = "P";}

    else
        {mSpecies = "P";};
};

void Molecule::move(bool occupied[ROWS][COLS], int rows, int cols){
    int nextX = x;
    int nextY = y;
    switch(rand() % 5){
        case 0: nextY--; break;
        case 1: nextY++; break;
        case 2: nextX--; break;
        case 3: nextX++; break;
        default: return;  // Stay in place.
    }
    if(nextX < 0 || nextY < 0 || nextX >= cols || nextY >= rows ||
       occupied[nextY][nextX]){
        return;
    }

    // Later molecules in this step see the new position immediately.
    occupied[y][x] = false;
    setPosition(nextX, nextY);
    occupied[y][x] = true;
}

//alternative formatting
    /*
    void f(){
        if (mBound == true){
            if(mSpecies == "S"){
                mSpecies = "I";
            } else if(mSpecies == "I"){
                mSpecies = "P";
            } else {
                mSpecies = "P";
        };
    };
    */

Molecule::Molecule(string mid, string msp, Molecule* m[], int Msize): mID(mid) {
    if(msp!="S" && msp!="I" && msp!="P"){
        throw invalid_argument("species must be S, I, or P");
    };
    mSpecies = msp;
    m[mCount] = mptr;
    mCount++;
}

Molecule::~Molecule(){}

string Molecule::getmID() const{
    return mID;}

string Molecule::getmSpecies() const{
    return mSpecies;}

int Molecule::getmCount(){
    return mCount;}

bool Molecule::getmBound(){
    return mBound;}

string Molecule::getmBindingPartner(){
    return mBindingPartner;}

bool Molecule::getmInCytosol(){
    return mInCytosol;}

int Molecule::getX() const{
    return x;}

int Molecule::getY() const{
    return y;}

void Molecule::setPosition(int newX, int newY){
    x = newX;
    y = newY;
}

// This overload moves a free molecule; f() above changes its species.
void Molecule::f(bool occupied[ROWS][COLS], int rows, int cols){
    if(!mBound && mInCytosol){
        move(occupied, rows, cols);
    }
}

void Molecule::setmBoundTrue(){
    mBound = true;}

void Molecule::setmBoundFalse(){
    mBound = false;}

void Molecule::setmBindingPartner(string oid){
    mBindingPartner = oid;}

void Molecule::removemBindingPartner(){
    mBindingPartner = "";}

void Molecule::diffuseToCytosol(){
    mInCytosol = true;
}

void Molecule::diffuseOutCytosol(){
    mInCytosol = false;
}

int Molecule::mCount = 0;

Enzyme::Enzyme(int eid, string cs, Enzyme* e[], int size, string esp): eID(esp+to_string(eid)), cognateSubstrate(cs), eSpecies(esp){
    e[eCount] = eptr;
    eCount++;
}

Enzyme::~Enzyme(){}

const string& Enzyme::geteID() const{
    return eID;
}

const string& Enzyme::geteSpecies() const{
    return eSpecies;
}

const Molecule* Enzyme::getSubstrate() const{
    return substrate;
}

int Enzyme::getX() const{
    return x;}

int Enzyme::getY() const{
    return y;}

void Enzyme::setPosition(int newX, int newY){
    x = newX;
    y = newY;
}

bool Enzyme::substrateEmpty(){
    if(substrate == nullptr){   // check that there's no substrate
        return true;
    } else { return false; };
}

bool Enzyme::isNextTo(const Molecule& molecule) const{
    int xDistance = abs(x - molecule.getX());
    int yDistance = abs(y - molecule.getY());
    return (xDistance == 1 && yDistance == 0) ||
           (xDistance == 0 && yDistance == 1);
}

Molecule* Enzyme::searchM(Molecule* M[], int size){
    for(int i = 0; i < size; i++){
        if( M[i] != nullptr && (*M[i]).getmSpecies() == cognateSubstrate &&
            !(*M[i]).getmBound() && (*M[i]).getmInCytosol() == true &&
            isNextTo(*M[i])) {
            (*M[i]).diffuseOutCytosol();
            return M[i];
        } // cursor adds a nullptr check M[i] != nullptr &&
    }

    return nullptr;
}

void Enzyme::bind(Molecule* Mi){
    if((*Mi).getmBound() == false){ // double check redundant with searchM
        (*Mi).setmBoundTrue();
        (*Mi).setmBindingPartner(this->eID);
        substrate = Mi;

    };

}

void Enzyme::transformMolecule(){
    (*substrate).f();    // simply call the molecule's transition function
}

void Enzyme::unbind(){
    Molecule* Mi = substrate;            // stop calling Mi the substrate
    (*Mi).setmBoundFalse();             // change the actual object to unbound
    (*Mi).removemBindingPartner();     // change the binding partner to empty string
    substrate = nullptr;              // reset the enzyme's substrate
}

void Enzyme::ef(Molecule* M[], int size){

    if(substrateEmpty() == true){            // if there is no substrate
        Molecule* Mi = searchM(M,size);     // search for a substrate in M
        if(Mi == nullptr){return;};     // searchM() returns nullptr when nothing is free; bind() would dereference it
        bind(Mi);                         // bind the selected molecule
        return;                          // terminate the transition fxn post binding

    } else if(substrateEmpty() == false){       // if this is false then there's a substrate
            if((*substrate).getmSpecies() == cognateSubstrate){ // if it's starting material / unreacted then
                transformMolecule(); // transform the starting material
                return;             // exit the function
            }
            else if( (*substrate).getmSpecies() != cognateSubstrate) { // if not the starting material
            unbind();             // then it is the end product, the rxn done -> unbind
            Molecule* Mi = searchM(M,size);     // search for a substrate in M
            if(Mi == nullptr){return;};     // searchM() returns nullptr when nothing is free; bind() would dereference it
            bind(Mi);                         // bind the selected molecule
            return;
            };
    };
}

int Enzyme::eCount = 0;

Ea::Ea(int eid, Enzyme* e[], int size): Enzyme(eid, "S", e, size, "Ea"){}

Ea::~Ea(){}

Eb::Eb(int eid, Enzyme* e[], int size): Enzyme(eid, "I", e, size, "Eb"){} // child constructor takes in arguments and decides where to put them in the parent constructor

Eb::~Eb(){}

void diffuseMolecules(Molecule* m[], int size){
    for(int i = 0; i < size; i++){
        if(m[i] != nullptr && (*m[i]).getmBound() == false){
            (*m[i]).diffuseToCytosol();
        };
    };
}

// Fisher-Yates: walk left to right and swap each slot with a random later one
// (j can equal i, which leaves that enzyme where it is). After i finishes, that
// position is locked; the leftover tail is still equally likely to land anywhere.
void shuffleE(Enzyme* e[], int eSize){
    for(int i = 0; i < eSize; i++){
        int j = i + (rand() % (eSize - i));
        Enzyme* temp = e[i];
        e[i] = e[j];
        e[j] = temp;
    }
}

// Same mix as shuffleE, but for the molecule pointer list F will walk this step.
void shuffleM(Molecule* m[], int mSize){
    for(int i = 0; i < mSize; i++){
        int j = i + (rand() % (mSize - i));
        Molecule* temp = m[i];
        m[i] = m[j];
        m[j] = temp;
    }
}

void fillOccupancy(Molecule* m[], int mSize, Enzyme* e[], int eSize,
                   bool occupied[ROWS][COLS], int rows, int cols){
    for(int y = 0; y < rows; y++){
        for(int x = 0; x < cols; x++){
            occupied[y][x] = false;
        }
    }
    // Include bound molecules: their last free cells are reserved for release.
    for(int i = 0; i < mSize; i++){
        if(m[i] != nullptr){
            occupied[m[i]->getY()][m[i]->getX()] = true;
        }
    }
    for(int i = 0; i < eSize; i++){
        if(e[i] != nullptr){
            occupied[e[i]->getY()][e[i]->getX()] = true;
        }
    }
}

void placeObjects(Molecule* m[], int mSize, Enzyme* e[], int eSize, int rows, int cols){
    bool taken[ROWS][COLS] = {};
    for(int i = 0; i < mSize; i++){
        int x, y;
        do{
            x = rand() % cols;
            y = rand() % rows;
        } while(taken[y][x]);
        taken[y][x] = true;
        m[i]->setPosition(x, y);
    }
    for(int i = 0; i < eSize; i++){
        int x, y;
        do{
            x = rand() % cols;
            y = rand() % rows;
        } while(taken[y][x]);
        taken[y][x] = true;
        e[i]->setPosition(x, y);
    }
}

void F(Molecule* m[], int mSize, Enzyme* e[], int eSize, int rows, int cols){
        // Copy the pointer lists so the originals keep their order.
        Enzyme* orderE[eSize];
        for(int i = 0; i < eSize; i++){
            orderE[i] = e[i];
        }
        shuffleE(orderE, eSize);
        Molecule* orderM[mSize];
        for(int i = 0; i < mSize; i++){
            orderM[i] = m[i];
        }
        shuffleM(orderM, mSize);

        // Move free molecules first, then let enzymes search the new positions.
        bool occupied[ROWS][COLS];
        fillOccupancy(m, mSize, e, eSize, occupied, rows, cols);
        for(int i = 0; i < mSize; i++){
            if(orderM[i] != nullptr){
                orderM[i]->f(occupied, rows, cols);
            }
        }
        for(int i = 0; i < eSize; i++){
            (*orderE[i]).ef(orderM, mSize);
        }
        // Newly unbound molecules become available only after all enzymes act.
        diffuseMolecules(m, mSize);
}

string pad(string text, int width){
    while(static_cast<int>(text.size()) < width){
        text += " ";
    }
    return text;
}

string moleculeLabel(const Molecule& molecule, bool detailed){
    if(detailed){
        // m1-S prints as S1; the number is the rest of mID after 'm'.
        return molecule.getmSpecies() + molecule.getmID().substr(1);
    }
    return molecule.getmSpecies();
}

string enzymeLabel(const Enzyme& enzyme, bool detailed){
    // Enzymes never move, so the species letter is enough even in detailed mode.
    string label = enzyme.geteSpecies();
    const Molecule* substrate = enzyme.getSubstrate();
    if(substrate != nullptr){
        label += ":" + moleculeLabel(*substrate, detailed);
    }
    return label;
}

void printState(int step, Molecule* M[], int mSize, Enzyme* E[], int eSize,
                bool detailed, int rows, int cols){
    string cells[ROWS][COLS];
    // A bound molecule's home cell stays empty until the enzyme releases it.
    for(int i = 0; i < mSize; i++){
        if(M[i] != nullptr && !M[i]->getmBound()){
            cells[M[i]->getY()][M[i]->getX()] = moleculeLabel(*M[i], detailed);
        }
    }
    for(int i = 0; i < eSize; i++){
        if(E[i] != nullptr){
            cells[E[i]->getY()][E[i]->getX()] = enzymeLabel(*E[i], detailed);
        }
    }

    int sCount = 0, iCount = 0, pCount = 0, eaCount = 0, ebCount = 0;
    // Bound molecules are still in M and count toward their current species.
    for(int i = 0; i < mSize; i++){
        if(M[i] != nullptr){
            string species = M[i]->getmSpecies();
            if(species == "S"){
                sCount++;
            } else if(species == "I"){
                iCount++;
            } else if(species == "P"){
                pCount++;
            }
        }
    }
    for(int i = 0; i < eSize; i++){
        if(E[i] != nullptr){
            if(E[i]->geteSpecies() == "Ea"){
                eaCount++;
            } else if(E[i]->geteSpecies() == "Eb"){
                ebCount++;
            }
        }
    }
    string counts[6] = {
        "Counts",
        "S: " + to_string(sCount),
        "I: " + to_string(iCount),
        "P: " + to_string(pCount),
        "Ea: " + to_string(eaCount),
        "Eb: " + to_string(ebCount)
    };

    if(isatty(STDOUT_FILENO)){
        cout << "\x1b[2J\x1b[H";
    } else if(step != 0){
        // Piped output, including tee frames.txt, keeps every frame with a divider.
        cout << "\n------------------------\n\n\n";
    }
    int cell = detailed ? CELL_DETAIL : CELL;
    cout << "t = " << step
         << "    labels: " << (detailed ? "detailed" : "simple")
         << "\n\nCytosol:\n\n\n";

    int countLine = 0;
    for(int y = 0; y < rows; y++){
        string row;
        for(int x = 0; x < cols; x++){
            row += pad(cells[y][x], cell);
        }
        if(countLine < 6){
            cout << pad(row, cols * cell + 1) << counts[countLine];
            countLine++;
        } else {
            cout << row;
        }
        cout << "\n";
        if(y + 1 < rows){
            cout << "\n";
        }
    }
    while(countLine < 6){
        cout << pad("", cols * cell + 1) << counts[countLine] << "\n";
        countLine++;
    }
    cout << "\n\nSpace: step. d: toggle IDs. q: quit.\n\n" << flush;
}

StepInput::StepInput(){
    if(!isatty(STDIN_FILENO)){
        return;
    }
    if(tcgetattr(STDIN_FILENO, &saved) == -1){
        return;
    }

    // Read Space without Enter, and handle Ctrl+C as a quit key.
    termios keys = saved;
    keys.c_lflag &= ~(ICANON | ECHO | ISIG);
    keys.c_cc[VMIN] = 1;
    keys.c_cc[VTIME] = 0;
    if(tcsetattr(STDIN_FILENO, TCSANOW, &keys) == -1){
        return;
    }
    active = true;
}

StepInput::~StepInput(){
    if(active){
        // Discard leftover simulation keystrokes on exit.
        tcsetattr(STDIN_FILENO, TCSAFLUSH, &saved);
    }
}
