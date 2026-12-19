# ifndef STEPINPUT_H
# define STEPINPUT_H

#include <termios.h>
#include <unistd.h>

class StepInput{
    private:
        termios saved{};
        bool active = false;

    public:
        StepInput();
        ~StepInput();
};

#endif
