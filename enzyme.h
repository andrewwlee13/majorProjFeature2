# ifndef ENZYME_H
# define ENZYME_H

#include "molecule.h"

class Enzyme{
    private:
        const string eID;
        Molecule* substrate = nullptr;
        Enzyme* eptr = this;
        static int eCount;
        const string cognateSubstrate;
        const string eSpecies;
        int x = 0;
        int y = 0;

    public:
        Enzyme(int eid, string cs, Enzyme* e[], int size, string esp);
        ~Enzyme();

        const string& geteID() const;
        const string& geteSpecies() const;
        const Molecule* getSubstrate() const;
        int getX() const;
        int getY() const;
        void setPosition(int newX, int newY);

        bool substrateEmpty();
        bool isNextTo(const Molecule& molecule) const;
        Molecule* searchM(Molecule* M[], int size);
        void bind(Molecule* Mi);
        void transformMolecule();
        void unbind();
        void ef(Molecule* M[], int size);
};

#endif
