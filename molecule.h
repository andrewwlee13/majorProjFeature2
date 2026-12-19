# ifndef MOLECULE_H
# define MOLECULE_H

#include "../constants.h"

class Enzyme;

class Molecule{
    private:
        const string mID;
        string mSpecies;
        Molecule* mptr = this;
        bool mBound = false;
        string mBindingPartner = "";
        bool mInCytosol = true;
        int x = 0;
        int y = 0;

        static int mCount;

        void f();
        void move(bool occupied[ROWS][COLS], int rows, int cols);

        friend class Enzyme;

    public:
        Molecule(string mid, string msp, Molecule* m[], int Msize);
        ~Molecule();

        string getmID() const;
        string getmSpecies() const;
        int getmCount();
        bool getmBound();
        string getmBindingPartner();
        bool getmInCytosol();
        int getX() const;
        int getY() const;
        void setPosition(int newX, int newY);
        void f(bool occupied[ROWS][COLS], int rows, int cols);

        void setmBoundTrue();
        void setmBoundFalse();
        void setmBindingPartner(string oid);
        void removemBindingPartner();
        void diffuseToCytosol();
        void diffuseOutCytosol();
};

#endif
