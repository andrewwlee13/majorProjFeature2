# ifndef EB_H
# define EB_H

#include "enzyme.h"

class Eb: public Enzyme{
    public:
        Eb(int eid, Enzyme* e[], int size);
        ~Eb();
};

#endif
