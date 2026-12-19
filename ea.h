# ifndef EA_H
# define EA_H

#include "enzyme.h"

class Ea: public Enzyme{
    public:
        Ea(int eid, Enzyme* e[], int size);
        ~Ea();
};

#endif
