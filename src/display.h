#ifndef _DISPLAY_H
#define _DISPLAY_H

#include "rebound.h"

struct reb_display_data; // simulation.h 用の前方宣言

// Current display orientation, settings, etc
struct reb_display_settings
{
private:
    bool isValid = false;
public:
    reb_mat4df view;
    int spheres = 0;                // Switches between point sprite and real spheres.
    int pause = 0;                  // Pauses visualization, but keep simulation running
    int wire = 0;                   // Shows/hides orbit wires.
    uint32_t breadcrumbs = 0;       // Number of past particle positions.
    int onscreentext = 0;           // Shows/hides onscreen text.
    int onscreenhelp = 0;           // Shows/hides onscreen help.
    int multisample = 0;            // Turn off/on multisampling.
    int ghostboxes = 0;             // Shows/hides ghost boxes.
    size_t reference = 0;           // reb_particle used as a reference for centering.

public:
    reb_display_settings() = default;
    ~reb_display_settings() = default;

    void clear()
    {
        view = { 0 };
        spheres = 0;
        pause = 0;
        wire = 0;
        breadcrumbs = 0;
        onscreentext = 0;
        onscreenhelp = 0;
        multisample = 0;
        ghostboxes = 0;
        reference = 0;
    }

    bool getIsValid() const { return isValid; }
    void setIsValid(bool val) { isValid = val; }
};

class reb_simulation;

class Tdisplay
{
private:
    static void reb_display_set_default_view(reb_simulation* const r, reb_display_settings& s);
//public:
//    static void reb_display_settings_init(reb_simulation* r, reb_display_settings& s);
};

#endif
