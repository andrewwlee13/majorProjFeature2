#include "functions.h"
#include <unistd.h>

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
