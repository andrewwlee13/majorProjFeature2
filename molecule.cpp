#include "molecule.h"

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
