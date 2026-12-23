#define strtok_r strtok_s
#include <algorithm>
#include <random>
#include <cstdint>
#include <cmath>
#include <cstdio>
#include <cassert>
#include <cstring>
#include "rebound_plus.h"
#include "rebound.h"
#include "rebound_internal.h"
#include "particle.h"
#include "treecell.h"
#include "boundary.h"
#include "simulation.h"
#include "orbit.h"
#include "tools.h"

 // Returns the Jacobi center of mass for a given particle. Used by python. Particle needs to be in a simulation.
uint32_t Treb_tools::reb_hash(const char *str) 
{
    // djb2 algorithm
    uint32_t hash = 5381;
    int c;
    while ((c = *str++)) 
    {
        hash = ((hash << 5) + hash) + (uint32_t)c;
    }
    return hash;
}

// Returns a random seed using C++ standard random_device
unsigned int Treb_tools::reb_tools_get_rand_seed()
{
    std::random_device rd;
    return rd();
}

/// Returns the angle f wrapped in the interval from 0 to 2*pi
double Treb_tools::reb_mod2pi(double f)
{
    const double pi2 = 2.*std::numbers::pi;
    return fmod(pi2 + fmod(f, pi2), pi2);
}

// Returns the Jacobi center of mass for a given particle. Used by python. Particle needs to be in a simulation.
double Treb_tools::reb_M_to_E(double e, double M)
{
    double E;
    double F;
    if (e < 1.)
    {
        // avoid numerical artefacts for negative numbers
        M = reb_mod2pi(M); 

        // Guess from Danby & Burkadt 1983 and Napier 2024
        double sigma = 1.;
        if (M > std::numbers::pi)
        {
            sigma = -1;
        }
        E = M + sigma * 0.71 * e;

        F = E - e*sin(E) - M;
        for(int i=0; i<100; i++)
        {
            E = E - F/(1.-e*cos(E));
            F = E - e*sin(E) - M;
            if(fabs(F) < 1.e-15)
            {
                break;
            }
        }
        E = reb_mod2pi(E);
    }
    else
    {
        E = M/fabs(M)*log(2.*fabs(M)/e + 1.8);

        F = E - e*sinh(E) + M;
        for(int i=0; i<100; i++)
        {
            E = E - F/(1.0 - e*cosh(E));
            F = E - e*sinh(E) + M;
            if(fabs(F) < 1.e-15)
            {
                break;
            }
        }
    }
    return E;
}

#define MIN_REL_ERROR 1.0e-12	///< Close to smallest relative floating point number, used for orbit calculation
#define MIN_INC 1.e-8		///< Below this inclination, the broken angles pomega and theta equal the corresponding 
                            ///< unbroken angles to within machine precision, so a practical boundary for planar orbits
                            //
#define MIN_ECC 1.e-8       ///< Below this eccentricity, corrections at order e^2 are below machine precision, so we use
                            ///< stable expressions accurate to O(e) for the mean longitude below for near-circular orbits.
                            // returns acos(num/denom), using disambiguator to tell which quadrant to return.  
                            // will return 0 or pi appropriately if num is larger than denom by machine precision
                            // and will return 0 if denom is exactly 0.



// Calculates right quadrant for acos(num/denom) using a disambiguator that is < 0 when acos in the range (0, -pi)
double Treb_tools::acos2(double cosine, double disambiguator)
{
    double val;
    if(cosine > -1. && cosine < 1.)
    {
        val = acos(cosine);
        if(disambiguator < 0.)
        {
            val = - val;
        }
    }
    else
    {
        val = (cosine <= -1.) ? std::numbers::pi : 0.;
    }
    return val;
}

// Returns the Jacobi center of mass for a given particle. Used by python. Particle needs to be in a simulation.
void Treb_tools::reb_tools_solve_kepler_pal(double h, double k, double lambda, double* p, double* q)
{
    double e2 = h*h + k*k;
    if (e2<0.3*0.3)
    { 
        // low e case
        double pn = 0;
        double qn = 0;

        int n=0;
        double f=0.;
        do{
            double f0 = qn*cos(pn)+pn*sin(pn)-(k*cos(lambda)+h*sin(lambda));
            double f1 = -qn*sin(pn)+pn*cos(pn)-(k*sin(lambda)-h*cos(lambda));

            double fac = 1./(qn-1.);
            double fd00 = fac*(qn*cos(pn)-cos(pn)+pn*sin(pn));
            double fd01 = fac*(pn*cos(pn)-qn*sin(pn)+sin(pn));
            double fd10 = fac*(-sin(pn));
            double fd11 = fac*(-cos(pn));

            qn -= fd00*f0+fd10*f1;
            pn -= fd01*f0+fd11*f1;
            f = sqrt(f0*f0+f1*f1);
        }while(n++<50 && f>1e-15);
        *p = pn;
        *q = qn;
    }
    else
    {  
        // high e case
        double pomega = atan2(h,k);
        double M = lambda-pomega;
        double e = sqrt(e2);
        double E = reb_M_to_E(e, M);
        *p = e*sin(E); 
        *q = e*cos(E); 
    }
}

// Converts particle to Pal coordinates
void Treb_tools::reb_tools_particle_to_pal(double G, reb_particle p, reb_particle primary, double *a, double* lambda, double* k, double* h, double* ix, double* iy)
{
    double x = p.x - primary.x;
    double y = p.y - primary.y;
    double z = p.z - primary.z;
    double vx = p.vx - primary.vx;
    double vy = p.vy - primary.vy;
    double vz = p.vz - primary.vz;
    double mu = G*(p.m+primary.m);
    double r2 = x*x + y*y + z*z;
    double r = sqrt(r2);
    double cx = y*vz - z*vy;
    double cy = z*vx - x*vz;
    double cz = x*vy - y*vx;
    double c2 = cx*cx + cy*cy + cz*cz;
    double c = sqrt(c2);
    double chat = x*vx + y*vy + z*vz;

    double fac = sqrt(2./(1.+cz/c))/c;
    *ix = -fac * cy;
    *iy = fac * cx;
    *k = c/mu*(vy-vz/(c+cz)*cy)-1./r*(x-z/(c+cz)*cx);
    *h = c/mu*(-vx+vz/(c+cz)*cx)-1./r*(y-z/(c+cz)*cy);
    double e2 = (*k)*(*k)+(*h)*(*h);
    *a = c2/(mu*(1.-e2));
    double l = 1.-sqrt(1.-e2);
    *lambda = atan2(-r*vx+r*vz*cx/(c+cz)-(*k)*chat/(2.-l), r*vy-r*vz*cy/(c+cz)+(*h)*chat/(2.-l))-chat/c*(1.-l);
}

// Returns a reb_orbit struct with all values set to nan. Used for error handling.
double Treb_tools::reb_tools_megno_deltad_delta(reb_simulation* const r)
{
    const reb_particle* const particles = r->particles_var.data();
    double deltad = 0;
    double delta2 = 0;
    for (size_t i=0;i<r->N;i++)
    {
        deltad += particles[i].vx * particles[i].x; 
        deltad += particles[i].vy * particles[i].y; 
        deltad += particles[i].vz * particles[i].z; 
        deltad += particles[i].ax * particles[i].vx; 
        deltad += particles[i].ay * particles[i].vy; 
        deltad += particles[i].az * particles[i].vz; 
        delta2 += particles[i].x  * particles[i].x; 
        delta2 += particles[i].y  * particles[i].y;
        delta2 += particles[i].z  * particles[i].z;
        delta2 += particles[i].vx * particles[i].vx; 
        delta2 += particles[i].vy * particles[i].vy;
        delta2 += particles[i].vz * particles[i].vz;
    }
    return deltad/delta2;
}

// Updates the running Y(t) and <Y> for the MEGNO chaos indicator. See Cincotta & Simó 2000, Celestial Mechanics and Dynamical Astronomy, 73, 195-209.
void Treb_tools::reb_tools_megno_update(reb_simulation* r, double dY, double dt_done)
{
    // Calculate running Y(t)
    r->megno_Ys += dY;
    double Y = r->megno_Ys/(r->cur_time - r->megno_initial_t);
    // Calculate average <Y> 
    r->megno_Yss += Y * dt_done;
    // Update covariance of (Y,t) and variance of t
    r->megno_n++;
    double _d_t = r->cur_time - r->megno_initial_t - r->megno_mean_t;
    r->megno_mean_t += _d_t/(double)r->megno_n;
    double _d_Y = simulation.reb_simulation_megno() - r->megno_mean_Y;
    r->megno_mean_Y += _d_Y/(double)r->megno_n;
    r->megno_cov_Yt += ((double)r->megno_n-1.)/(double)r->megno_n 
    *(r->cur_time - r->megno_initial_t - r->megno_mean_t)
    *(simulation.reb_simulation_megno()-r->megno_mean_Y);
    r->megno_var_t  += ((double)r->megno_n-1.)/(double)r->megno_n 
    *(r->cur_time - r->megno_initial_t - r->megno_mean_t)
    *(r->cur_time - r->megno_initial_t - r->megno_mean_t);
}
