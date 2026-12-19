# ifndef FUNCTIONS_H
# define FUNCTIONS_H

#include "../classes/molecule.h"
#include "../classes/enzyme.h"

void diffuseMolecules(Molecule* m[], int size);
void shuffleE(Enzyme* e[], int eSize);
void shuffleM(Molecule* m[], int mSize);
void fillOccupancy(Molecule* m[], int mSize, Enzyme* e[], int eSize,
                   bool occupied[ROWS][COLS], int rows, int cols);
void placeObjects(Molecule* m[], int mSize, Enzyme* e[], int eSize, int rows, int cols);
void F(Molecule* m[], int mSize, Enzyme* e[], int eSize, int rows, int cols);  // shuffles local copies; M and E are unchanged
void printState(int step, Molecule* M[], int mSize, Enzyme* E[], int eSize,
                bool detailed, int rows, int cols);

#endif
