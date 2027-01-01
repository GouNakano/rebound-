/**
 * @file    integrator_janus.c
 * @brief   Janus integration scheme.
 * @author  Hanno Rein <hanno@hanno-rein.de>
 * @details This file implements the Janus integration scheme.  
 * Described in Rein & Tamayo 2017.
 * 
 * @section LICENSE
 * Copyright (c) 2017 Hanno Rein, Daniel Tamayo
 *
 * This file is part of rebound.
 *
 * rebound is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * rebound is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with rebound.  If not, see <http://www.gnu.org/licenses/>.
 *
 */

#include <string.h>
#include "rebound.h"
#include "particle.h"
#include "tools.h"
#include "gravity.h"
#include "boundary.h"
#include "binarydata.h"
#include "simulation.h"
#include "integrator.h"

extern const reb_integrator reb_integrator_janus;
extern const reb_binarydata_field_descriptor reb_integrator_janus_field_descriptor_list[];

const reb_integrator reb_integrator_janus = {
    .documentation = 
        "Janus is a bit-wise time-reversible high-order symplectic integrator "
        "using a mix of floating point and integer arithmetic. The basic idea and "
        "this specific implementation is described in [Rein & Tamayo (2018)]."
        "\n\n"
        "[Rein & Tamayo (2018)]: https://ui.adsabs.harvard.edu/abs/2018MNRAS.473.3351R/abstract\n"
    ,
    .step = Tintegrator::reb_integrator_janus_step,
    .synchronize = Tintegrator::reb_integrator_janus_synchronize,
    .create = Tintegrator::reb_integrator_janus_create,
    .free = Tintegrator::reb_integrator_janus_free,
    .field_descriptor_list = reb_integrator_janus_field_descriptor_list,
};

const reb_binarydata_field_descriptor reb_integrator_janus_field_descriptor_list[] = {
    { "Scale of the problem. Positions get divided by this number before the conversion to an integer. Default: 1e-16.", 
        REB_DOUBLE,      "scale_pos",           offsetof(reb_integrator_janus_state, scale_pos), 0, 0, 0},
    { "Scale of the problem. Velocities get divided by this number before the conversion to an integer. Default: 1e-16.", 
        REB_DOUBLE,      "scale_vel",           offsetof(reb_integrator_janus_state, scale_vel), 0, 0, 0},
    { "The order of the scheme. Supported values: 2, 4, 6, 8, 10. Default is 6.", 
        REB_UINT,        "order",               offsetof(reb_integrator_janus_state, order), 0, 0, 0},
    { "If this flag is set, then JANUS will recalculate the integer coordinates from floating point coordinates at the next timestep.", 
        REB_UINT,        "recalculate_integer_coordinates_this_timestep", offsetof(reb_integrator_janus_state, recalculate_integer_coordinates_this_timestep), 0, 0, 0},
    { "", REB_POINTER,     "p_int",               offsetof(reb_integrator_janus_state, p_int), offsetof(reb_integrator_janus_state, N_allocated), sizeof(reb_particle_int), 0},
    { 0 }, // Null terminated list
};

// This function is called when the integrator is about to take a step
void* Tintegrator::reb_integrator_janus_create()
{
    reb_integrator_janus_state* janus = new (std::nothrow) reb_integrator_janus_state();
    if (janus == nullptr) 
    {
        return nullptr;
    }
    janus->recalculate_integer_coordinates_this_timestep = 0;
    janus->order = 6;
    janus->scale_pos = 1e-16;
    janus->scale_vel = 1e-16;
    return janus;
}

// This function is called when the integrator is about to take a step
void Tintegrator::reb_integrator_janus_free(void* state)
{
    reb_integrator_janus_state* janus = (reb_integrator_janus_state*)state;
    delete janus;
}

// This function is called when the integrator is about to take a step
double Tintegrator::gg(reb_janus_scheme s, unsigned int stage)
{
    if (stage<(s.stages+1)/2)
    {
        return s.gamma[stage];
    }
    else
    {
        return s.gamma[ (s.stages-1-stage)%17 ]; // modulo only needed to avoid compiler warning
    }
}

// This function converts the floating point coordinates to integer coordinates
void Tintegrator::to_int(std::vector<reb_particle_int>& psi, std::vector<reb_particle>& ps, size_t N, double scale_pos, double scale_vel)
{
    for(size_t i=0; i<N; i++)
    { 
        psi[i].x  = (REB_PARTICLE_INT_TYPE)(ps[i].x/scale_pos); 
        psi[i].y  = (REB_PARTICLE_INT_TYPE)(ps[i].y/scale_pos); 
        psi[i].z  = (REB_PARTICLE_INT_TYPE)(ps[i].z/scale_pos); 
        psi[i].vx = (REB_PARTICLE_INT_TYPE)(ps[i].vx/scale_vel); 
        psi[i].vy = (REB_PARTICLE_INT_TYPE)(ps[i].vy/scale_vel); 
        psi[i].vz = (REB_PARTICLE_INT_TYPE)(ps[i].vz/scale_vel); 
    }
}

// This function converts the integer coordinates to floating point coordinates
void Tintegrator::to_double(std::vector<reb_particle>& ps, std::vector<reb_particle_int>& psi, size_t N, double scale_pos, double scale_vel)
{
    for(size_t i=0; i<N; i++)
    { 
        ps[i].x  = ((double)psi[i].x)*scale_pos; 
        ps[i].y  = ((double)psi[i].y)*scale_pos; 
        ps[i].z  = ((double)psi[i].z)*scale_pos; 
        ps[i].vx = ((double)psi[i].vx)*scale_vel; 
        ps[i].vy = ((double)psi[i].vy)*scale_vel; 
        ps[i].vz = ((double)psi[i].vz)*scale_vel; 
    }
}

// This function is called when the integrator is about to take a step
void Tintegrator::drift(reb_simulation* r, double dt, double scale_pos, double scale_vel)
{
    reb_integrator_janus_state* janus = (reb_integrator_janus_state*)r->integrator.state;
    const size_t N = r->N;
    for(size_t i=0; i<N; i++)
    {
        janus->p_int[i].x += (REB_PARTICLE_INT_TYPE)(dt*(double)janus->p_int[i].vx*scale_vel/scale_pos) ;
        janus->p_int[i].y += (REB_PARTICLE_INT_TYPE)(dt*(double)janus->p_int[i].vy*scale_vel/scale_pos) ;
        janus->p_int[i].z += (REB_PARTICLE_INT_TYPE)(dt*(double)janus->p_int[i].vz*scale_vel/scale_pos) ;
    }
}

void Tintegrator::kick(reb_simulation* r, double dt, double scale_vel)
{
    reb_integrator_janus_state* janus = (reb_integrator_janus_state*)r->integrator.state;
    const size_t N = r->N;
    for(size_t i=0; i<N; i++)
    {
        janus->p_int[i].vx += (REB_PARTICLE_INT_TYPE)(dt*r->particles[i].ax/scale_vel) ;
        janus->p_int[i].vy += (REB_PARTICLE_INT_TYPE)(dt*r->particles[i].ay/scale_vel) ;
        janus->p_int[i].vz += (REB_PARTICLE_INT_TYPE)(dt*r->particles[i].az/scale_vel) ;
    }
}
// This function is called when the integrator is about to take a step
void Tintegrator::reb_integrator_janus_step(reb_simulation* r, void* state)
{
    r->gravity_ignore_terms = REB_GRAVITY_IGNORE_TERMS_NONE;
    reb_integrator_janus_state* janus = (reb_integrator_janus_state*)state;
    const size_t N = r->N;
    const double dt = r->dt;
    const double scale_vel  = janus->scale_vel;
    const double scale_pos  = janus->scale_pos;
    if (janus->N_allocated != N)
    {
        janus->N_allocated = N;
        janus->p_int.resize(N);
        janus->recalculate_integer_coordinates_this_timestep = 1;
    }

    if (janus->recalculate_integer_coordinates_this_timestep==1)
    {
        to_int(janus->p_int, r->particles, N, scale_pos, scale_vel); 
        janus->recalculate_integer_coordinates_this_timestep = 0;
    }

    reb_janus_scheme s;
    switch (janus->order)
    {
        case 2:
        {
            s = s1odr2;
            break;
        }
        case 4:
        {
            s = s5odr4;
            break;
        }
        case 6:
        {
            s = s9odr6a;
            break;
        }
        case 8:
        {
            s = s15odr8;
            break;
        }
        case 10:
        {
            s = s33odr10c;
            break;
        }
        default:
        {
            s = s1odr2;
            simulation.reb_simulation_error("Order not supported in JANUS.");
        }
    }

    drift(r,gg(s,0)*dt/2.,scale_pos,scale_vel);
    to_double(r->particles, janus->p_int, r->N, scale_pos, scale_vel); 

    simulation.reb_simulation_update_acceleration();    

    kick(r,gg(s,0)*dt, scale_vel);
    for (unsigned int i=1; i<s.stages; i++)
    {
        drift(r,(gg(s,i-1)+gg(s,i))*dt/2.,scale_pos,scale_vel);
        to_double(r->particles, janus->p_int, N, scale_pos, scale_vel); 
        simulation.reb_simulation_update_acceleration();
        kick(r,gg(s,i)*dt, scale_vel);
    }
    drift(r,gg(s,s.stages-1)*dt/2.,scale_pos,scale_vel);

    // Small overhead here: Always get positions and velocities in floating point at 
    // the end of the timestep.
    reb_integrator_janus_synchronize(r, state);

    r->cur_time += r->dt;
}

// This function is called when the integrator is about to take a step
void Tintegrator::reb_integrator_janus_synchronize(reb_simulation* r, void* state)
{
    reb_integrator_janus_state* janus = (reb_integrator_janus_state*)state;
    if (janus->N_allocated==r->N)
    {
        to_double(r->particles, janus->p_int, r->N, janus->scale_pos, janus->scale_vel); 
    }
}
