#include "stepinput.h"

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
