#include <cmath>
#include <random>
#include <algorithm>
#include "rebound.h"
#include "rebound_internal.h"
#include <math.h>
#include "particle.h"
#include "simulation.h"
#include "boundary.h"
#include "treecell.h"
#include "collision.h"

void Tcollision::reb_collision_search(reb_simulation* const r)
{
    r->N_collisions = 0;
    size_t N_root = r->N_root_x*r->N_root_y*r->N_root_z;

    const std::vector<size_t>& map = r->map;                               // Only check a subset of particles?
    size_t N_projectiles = map.size() > 0 ? r->N_map : r->N;       // Number of projectiles = all particles operated on

    // Number of targets can be less than N_projectiles if set by user or one of the integrators to check 
    // collisions in O(N_projectiles * N_targets) rather than O(N^2).
    size_t N_targets = r->N_targets != SIZE_MAX ? r->N_targets : N_projectiles; 

    const std::vector<reb_particle>& particles = r->particles;
    switch (r->collision)
    {
        case REB_COLLISION_NONE:
        {
            break;
		}
        case REB_COLLISION_DIRECT:
        {
            // Loop over ghost boxes, but only the inner most ring.
            int N_ghost_xcol = (r->N_ghost_x>1?1:r->N_ghost_x);
            int N_ghost_ycol = (r->N_ghost_y>1?1:r->N_ghost_y);
            int N_ghost_zcol = (r->N_ghost_z>1?1:r->N_ghost_z);
            for (int gbx=-N_ghost_xcol; gbx<=N_ghost_xcol; gbx++)
            {
                for (int gby=-N_ghost_ycol; gby<=N_ghost_ycol; gby++)
                {
                    for (int gbz=-N_ghost_zcol; gbz<=N_ghost_zcol; gbz++)
                    {
                        // Loop over all projectiles
                        for (size_t i=0;i<N_projectiles;i++)
                        {
                            if (reb_sigint > 1)
                            {
                                return;
                            }
                            size_t ip = map.size() > 0 ? map[i] : i;
                            reb_particle p1 = particles[ip];
                            struct reb_vec6d gborig = Treb_boundary::reb_boundary_get_ghostbox(r, gbx,gby,gbz);
                            struct reb_vec6d gb = gborig;
                            // Precalculate shifted position 
                            gb.x += p1.x;
                            gb.y += p1.y;
                            gb.z += p1.z;
                            gb.vx += p1.vx;
                            gb.vy += p1.vy;
                            gb.vz += p1.vz;
                            // Loop over all targets
                            for (size_t j=0;j<N_targets;j++)
                            {
                                // Do not collide particle with itself.
                                if (i==j) 
                                {
                                    continue;
                                }
                                size_t jp = map.size() > 0 ? map[j] : j;
                                reb_particle p2 = particles[jp];
                                double dx = gb.x - p2.x; 
                                double dy = gb.y - p2.y; 
                                double dz = gb.z - p2.z; 
                                double sr = p1.r + p2.r; 
                                double r2 = dx*dx+dy*dy+dz*dz;
                                // Check if particles are overlapping 
                                if (r2 > sr * sr)
                                {
                                    continue;
                                }
                                double dvx = gb.vx - p2.vx; 
                                double dvy = gb.vy - p2.vy; 
                                double dvz = gb.vz - p2.vz; 
                                // Check if particles are approaching each other
                                if (dvx * dx + dvy * dy + dvz * dz > 0)
                                {
                                    continue;
                                }
                                // Add particles to collision array.
                                if (r->N_allocated_collisions<=r->N_collisions)
                                {
                                    // Allocate memory if there is no space in array.
                                    // Init to 32 if no space has been allocated yet, otherwise double it.
                                    r->N_allocated_collisions = r->N_allocated_collisions ? r->N_allocated_collisions * 2 : 32;
                                    r->collisions.resize(r->N_allocated_collisions);
                                }
                                r->collisions[r->N_collisions].p1 = ip;
                                r->collisions[r->N_collisions].p2 = jp;
                                r->collisions[r->N_collisions].gb = gborig;
                                r->N_collisions++;
                            }
                        }
                    }
                }
            }
            break;
        }
        case REB_COLLISION_LINE:
        {
            double dt_last_done = r->dt_last_done;
            // Loop over ghost boxes, but only the inner most ring.
            int N_ghost_xcol = (r->N_ghost_x>1?1:r->N_ghost_x);
            int N_ghost_ycol = (r->N_ghost_y>1?1:r->N_ghost_y);
            int N_ghost_zcol = (r->N_ghost_z>1?1:r->N_ghost_z);
            for (int gbx=-N_ghost_xcol; gbx<=N_ghost_xcol; gbx++)
            {
                for (int gby=-N_ghost_ycol; gby<=N_ghost_ycol; gby++)
                {
                    for (int gbz=-N_ghost_zcol; gbz<=N_ghost_zcol; gbz++)
                    {
                        // Loop over all projectiles
                        for (size_t i=0;i<N_projectiles;i++)
                        {
                            if (reb_sigint > 1)
                            {
                                return;
                            }
                            size_t ip = map.size() > 0 ? map[i] : i;
                            reb_particle p1 = particles[ip];
                            reb_vec6d gborig = Treb_boundary::reb_boundary_get_ghostbox(r, gbx,gby,gbz);
                            reb_vec6d gb = gborig;
                            // Precalculate shifted position 
                            gb.x += p1.x;
                            gb.y += p1.y;
                            gb.z += p1.z;
                            gb.vx += p1.vx;
                            gb.vy += p1.vy;
                            gb.vz += p1.vz;
                            // Loop over all projectiles // TODO: Make this work with N_targets
                            for (size_t j=i+1;j<N_projectiles;j++)
                            {
                                size_t jp = map.size() > 0 ? map[j] : j;
                                reb_particle p2 = particles[jp];
                                const double dx1 = gb.x - p2.x; // distance at end
                                const double dy1 = gb.y - p2.y;
                                const double dz1 = gb.z - p2.z;
                                const double r1 = (dx1*dx1 + dy1*dy1 + dz1*dz1);
                                const double dvx1 = gb.vx - p2.vx; 
                                const double dvy1 = gb.vy - p2.vy;
                                const double dvz1 = gb.vz - p2.vz;
                                const double dx2 = dx1 -dt_last_done*dvx1; // distance at beginning
                                const double dy2 = dy1 -dt_last_done*dvy1;
                                const double dz2 = dz1 -dt_last_done*dvz1;
                                const double r2 = (dx2*dx2 + dy2*dy2 + dz2*dz2);
                                const double t_closest = (dx1*dvx1 + dy1*dvy1 + dz1*dvz1)/(dvx1*dvx1 + dvy1*dvy1 + dvz1*dvz1);

                                double rmin2_ab = (std::min)(r1,r2);
                                if (t_closest/dt_last_done>=0. && t_closest/dt_last_done<=1.)
                                {
                                    const double dx3 = dx1-t_closest*dvx1; // closest approach
                                    const double dy3 = dy1-t_closest*dvy1;
                                    const double dz3 = dz1-t_closest*dvz1;
                                    const double r3 = (dx3*dx3 + dy3*dy3 + dz3*dz3);
                                    rmin2_ab = (std::min)(rmin2_ab, r3);
                                }
                                double rsum = p1.r + p2.r;
                                if (rmin2_ab > rsum * rsum)
                                {
                                    continue;
                                }

                                // Add particles to collision array.
                                if (r->N_allocated_collisions<=r->N_collisions)
                                {
                                    // Allocate memory if there is no space in array.
                                    // Init to 32 if no space has been allocated yet, otherwise double it.
                                    r->N_allocated_collisions = r->N_allocated_collisions ? r->N_allocated_collisions * 2 : 32;
                                    r->collisions.resize(r->N_allocated_collisions);
                                }
                                r->collisions[r->N_collisions].p1 = ip;
                                r->collisions[r->N_collisions].p2 = jp;
                                r->collisions[r->N_collisions].gb = gborig;
                                r->N_collisions++;
                            }
                        }
                    }
                }
            }
            break;
        }
        case REB_COLLISION_TREE:
        {
            // Construct tree
            Ttreecell::reb_tree_construct(r);          
            // Loop over ghost boxes, but only the inner most ring.
            int N_ghost_xcol = (r->N_ghost_x>1?1:r->N_ghost_x);
            int N_ghost_ycol = (r->N_ghost_y>1?1:r->N_ghost_y);
            int N_ghost_zcol = (r->N_ghost_z>1?1:r->N_ghost_z);
            const std::vector<reb_particle>& particles = r->particles;
            // Find second largest radius
            size_t l1 = SIZE_MAX;
            size_t l2 = SIZE_MAX;
            simulation.reb_simulation_two_largest_particles(&l1, &l2);
            double second_largest_radius = 0;
            if (l2 != SIZE_MAX){
                second_largest_radius = r->particles[l2].r;
            }

            // Loop over all particles
            for (size_t i=0;i<N_projectiles;i++)
            {
                if (reb_sigint > 1)
                {
                    Ttreecell::reb_tree_delete(r);
                    return;
                }
                reb_particle p1 = particles[i];
                struct reb_collision collision_nearest;
                collision_nearest.p1 = i;
                collision_nearest.p2 = SIZE_MAX;
                double p1_r = p1.r;
                // Loop over ghost boxes.
                for (int gbx=-N_ghost_xcol; gbx<=N_ghost_xcol; gbx++)
                {
                    for (int gby=-N_ghost_ycol; gby<=N_ghost_ycol; gby++)
                    {
                        for (int gbz=-N_ghost_zcol; gbz<=N_ghost_zcol; gbz++)
                        {
                            // Calculated shifted position (for speedup). 
                            struct reb_vec6d gb = Treb_boundary::reb_boundary_get_ghostbox(r, gbx,gby,gbz);
                            struct reb_vec6d gbunmod = gb;
                            gb.x += p1.x; 
                            gb.y += p1.y; 
                            gb.z += p1.z; 
                            gb.vx += p1.vx; 
                            gb.vy += p1.vy; 
                            gb.vz += p1.vz; 
                            // Loop over all root boxes.
                            for (size_t ri=0;ri<N_root;ri++)
                            {
                                Ttreecell* rootcell = r->tree_root[ri];
                                if (rootcell!=nullptr)
                                {
                                    rootcell->reb_tree_get_nearest_neighbour_in_cell(r, gb, gbunmod, (int)ri, p1_r, second_largest_radius, &collision_nearest);
                                }
                            }
                        }
                    }
                }
                // Continue if no collision was found
                if (collision_nearest.p2 == SIZE_MAX)
                {
                    continue;
                }
            }
            Ttreecell::reb_tree_delete(r);

            break;
        }
        case REB_COLLISION_LINETREE:
        {
            // Calculate max drift (can also be stored in tree for further speedup)
            double vmax2 = 0.;
            for (size_t i=0;i<N_projectiles;i++){
                reb_particle p1 = particles[i];
                vmax2 = (std::max)(vmax2, p1.vx*p1.vx + p1.vy*p1.vy + p1.vz*p1.vz);
            }
            double maxdrift = r->dt_last_done*sqrt(vmax2);
            // Construct tree
            Ttreecell::reb_tree_construct(r);          

            // Loop over ghost boxes, but only the inner most ring.
            int N_ghost_xcol = (r->N_ghost_x>1?1:r->N_ghost_x);
            int N_ghost_ycol = (r->N_ghost_y>1?1:r->N_ghost_y);
            int N_ghost_zcol = (r->N_ghost_z>1?1:r->N_ghost_z);
            const std::vector<reb_particle>& particles = r->particles;
            // Loop over all particles
            for (size_t i=0;i<N_projectiles;i++)
            {
                if (reb_sigint > 1)
                {
                    Ttreecell::reb_tree_delete(r);
                    return;
                }
                reb_particle p1 = particles[i];
                struct reb_collision collision_nearest;
                collision_nearest.p1 = i;
                collision_nearest.p2 = SIZE_MAX;
                double p1_r = p1.r;
                // Add drift during last timestep
                double p1_r_plus_dtv = p1_r + r->dt_last_done*sqrt(p1.vx*p1.vx + p1.vy*p1.vy + p1.vz*p1.vz);
                // Loop over ghost boxes.
                for (int gbx=-N_ghost_xcol; gbx<=N_ghost_xcol; gbx++)
                {
                    for (int gby=-N_ghost_ycol; gby<=N_ghost_ycol; gby++)
                    {
                        for (int gbz=-N_ghost_zcol; gbz<=N_ghost_zcol; gbz++)
                        {
                            // Calculated shifted position (for speedup). 
                            struct reb_vec6d gb = Treb_boundary::reb_boundary_get_ghostbox(r, gbx,gby,gbz);
                            struct reb_vec6d gbunmod = gb;
                            gb.x += p1.x; 
                            gb.y += p1.y; 
                            gb.z += p1.z; 
                            gb.vx += p1.vx; 
                            gb.vy += p1.vy; 
                            gb.vz += p1.vz; 
                            // Loop over all root boxes.
                            for (size_t ri=0;ri<N_root;ri++)
                            {
                                Ttreecell* rootcell = r->tree_root[ri];
                                if (rootcell != nullptr)
                                {
                                    rootcell->reb_tree_check_for_overlapping_trajectories_in_cell(r, gb, gbunmod,(int)ri,p1_r,p1_r_plus_dtv,&collision_nearest,maxdrift);
                                }
                            }
                        }
                    }
                }
                // Continue if no collision was found
                if (collision_nearest.p2 == SIZE_MAX)
                {
                    continue;
                }
            }
            Ttreecell::reb_tree_delete(r);

            break;
        }
        default:
        {
            Trebound::reb_exit("Collision routine not implemented.");
        }
    }

    // randomize
    if (r->N_collisions > 1)
    {
        std::mt19937 rng(r->rand_seed);
        std::uniform_int_distribution<size_t> dist(0, r->N_collisions - 1);
        for (size_t i = 0; i < r->N_collisions; i++)
        {
            size_t new_idx = dist(rng);
            std::swap(r->collisions[i], r->collisions[new_idx]);
        }
        r->rand_seed = rng();
    }

    // Loop over all collisions previously found in reb_collision_search().
    REB_COLLISION_RESOLVE_OUTCOME (*resolve) (reb_simulation* const r, reb_collision c) = r->collision_resolve;
    if (resolve==nullptr)
    {
        // Default is to throw an exception
        resolve = Tcollision::reb_collision_resolve_halt;
    }

    for (size_t i=0;i<r->N_collisions;i++)
    {
        struct reb_collision c = r->collisions[i];
        if (c.p1 != SIZE_MAX && c.p2 != SIZE_MAX)
        {
            // Resolve collision
            REB_COLLISION_RESOLVE_OUTCOME outcome = resolve(r, c);

            // Remove particles
            if (outcome & REB_COLLISION_RESOLVE_OUTCOME_REMOVE_P1)
            {
                // Remove p1
                bool removedp1 = (simulation.reb_simulation_remove_particle(c.p1) == 0);
                if (removedp1 == true)
                {
                    if (c.p2 > c.p1 && c.p2!=SIZE_MAX)
                    {
                        c.p2--;
                    }
                    for (size_t j=i+1;j<r->N_collisions;j++)
                    { 
                        // Update other collisions
                        reb_collision* cp = &(r->collisions[j]);
                        // Skip collisions which involve the removed particle
                        if (cp->p1==c.p1 || cp->p2==c.p1)
                        {
                            cp->p1 = SIZE_MAX;
                            cp->p2 = SIZE_MAX;
                        }
                        // Adjust collisions
                        if (cp->p1 > c.p1 && cp->p1!=SIZE_MAX)
                        {
                            cp->p1--;
                        }
                        if (cp->p2 > c.p1 && cp->p2!=SIZE_MAX)
                        {
                            cp->p2--;
                        }
                    }
                }
            }
            if (outcome & REB_COLLISION_RESOLVE_OUTCOME_REMOVE_P2)
            {
                // Remove p1
                int removedp2 = !simulation.reb_simulation_remove_particle(c.p2);
                if (removedp2)
                { 
                    // Update other collisions
                    for (size_t j=i+1;j<r->N_collisions;j++)
                    {
                        reb_collision* cp = &(r->collisions[j]);
                        // Skip collisions which involve the removed particle
                        if (cp->p1==c.p2 || cp->p2==c.p2)
                        {
                            cp->p1 = SIZE_MAX;
                            cp->p2 = SIZE_MAX;
                        }
                        // Adjust collisions
                        if (cp->p1 > c.p2 && cp->p1!=SIZE_MAX)
                        {
                            cp->p1--;
                        }
                        if (cp->p2 > c.p2 && cp->p2!=SIZE_MAX)
                        {
                            cp->p2--;
                        }
                    }
                }
            }
        }
    }
}

// Resolve collision by bouncing two hard spheres off each other.
enum REB_COLLISION_RESOLVE_OUTCOME reb_collision_resolve_hardsphere(reb_simulation* const r, reb_collision c)
{
    std::vector<reb_particle>& particles = r->particles;
    reb_particle p1 = particles[c.p1];
    reb_particle p2;

    p2 = particles[c.p2];

    const reb_vec6d& gb = c.gb;
    double x21  = p1.x + gb.x  - p2.x; 
    double y21  = p1.y + gb.y  - p2.y; 
    double z21  = p1.z + gb.z  - p2.z; 
    double rp   = p1.r+p2.r;
    double oldvyouter;
    if (x21>0)
    {
        oldvyouter = p1.vy;
    }
    else
    {
        oldvyouter = p2.vy;
    }
    if (rp*rp < x21*x21 + y21*y21 + z21*z21)
    {
        return REB_COLLISION_RESOLVE_OUTCOME_REMOVE_NONE;
    }
    double vx21 = p1.vx + gb.vx - p2.vx; 
    double vy21 = p1.vy + gb.vy - p2.vy; 
    double vz21 = p1.vz + gb.vz - p2.vz; 

    if (vx21*x21 + vy21*y21 + vz21*z21 >0)
    {
        // not approaching
        return REB_COLLISION_RESOLVE_OUTCOME_REMOVE_NONE; 
    }
    // Bring the to balls in the xy plane.
    // NOTE: this could probably be an atan (which is faster than atan2)
    double theta  = atan2(z21,y21);
    double stheta = sin(theta);
    double ctheta = cos(theta);
    double vy21n  = ctheta * vy21 + stheta * vz21;    
    double y21n   = ctheta * y21 + stheta * z21;    

    // Bring the two balls onto the positive x axis.
    double phi    = atan2(y21n,x21);
    double cphi   = cos(phi);
    double sphi   = sin(phi);
    double vx21nn = cphi * vx21  + sphi * vy21n;        

    // Coefficient of restitution
    double eps= 1; // perfect bouncing by default 
    if (r->coefficient_of_restitution)
    {
        eps = r->coefficient_of_restitution(r, vx21nn);
    }
    double dvx2 = -(1.0+eps)*vx21nn;
    double minr = (p1.r>p2.r)?p2.r:p1.r;
    double maxr = (p1.r<p2.r)?p2.r:p1.r;
    double mindv= minr*r->minimum_collision_velocity;
    double _r = sqrt(x21*x21 + y21*y21 + z21*z21);
    mindv *= 1.-(_r - maxr)/minr;
    if (mindv>maxr*r->minimum_collision_velocity)
    {
        mindv = maxr*r->minimum_collision_velocity;
    }
    if (dvx2<mindv) 
    {
        dvx2 = mindv;
	}
    // Now we are rotating backwards
    double dvx2n = cphi * dvx2;        
    double dvy2n = sphi * dvx2;        
    double dvy2nn = ctheta * dvy2n;    
    double dvz2nn = stheta * dvy2n;    

    // Applying the changes to the particles.
    const double p2pf = p1.m/(p1.m+p2.m);
    particles[c.p2].vx -=    p2pf*dvx2n;
    particles[c.p2].vy -=    p2pf*dvy2nn;
    particles[c.p2].vz -=    p2pf*dvz2nn;
	// Applying the changes to the particles.
    const double p1pf = p2.m/(p1.m+p2.m);
    particles[c.p1].vx +=    p1pf*dvx2n; 
    particles[c.p1].vy +=    p1pf*dvy2nn; 
    particles[c.p1].vz +=    p1pf*dvz2nn; 

    // Return y-momentum change
    if (x21>0)
    {
        r->collisions_plog += -fabs(x21)*(oldvyouter-particles[c.p1].vy) * p1.m;
        r->collisions_log_n ++;
    }
    else
    {
        r->collisions_plog += -fabs(x21)*(oldvyouter-particles[c.p2].vy) * p2.m;
        r->collisions_log_n ++;
    }
    return REB_COLLISION_RESOLVE_OUTCOME_REMOVE_NONE;
}

REB_COLLISION_RESOLVE_OUTCOME Tcollision::reb_collision_resolve_halt(reb_simulation* const r, reb_collision c)
{
    r->status = REB_STATUS_COLLISION;
    // TODO: Add an easy way to find the triggering collision from user side
    return REB_COLLISION_RESOLVE_OUTCOME_REMOVE_NONE; // don't remove either particle
}

REB_COLLISION_RESOLVE_OUTCOME Tcollision::reb_collision_resolve_merge(reb_simulation* const r, reb_collision c)
{
    // Every collision will cause two callbacks (with p1/p2 interchanged).
    // Always remove particle with larger index and merge into lower index particle.
    // This will keep N_active meaningful even after mergers.
    int swap = 0;
    size_t i = c.p1;
    size_t j = c.p2;
    if (j<i)
    {
        swap = 1;
        i = c.p2;
        j = c.p1;
    }

    reb_particle* pi = &(r->particles[i]);
    reb_particle* pj = &(r->particles[j]);

    double invmass = 1.0/(pi->m + pj->m);

    //Scale out energy from collision - initial energy
    double Ei=0, Ef=0;
    if(r->track_energy_offset)
    {
        double vix = pi->vx;
        double viy = pi->vy;
        double viz = pi->vz;
        Ei += 0.5*pi->m*(vix*vix + viy*viy + viz*viz);
        double vjx = pj->vx;
        double vjy = pj->vy;
        double vjz = pj->vz;
        Ei += 0.5*pj->m*(vjx*vjx + vjy*vjy + vjz*vjz);
        const size_t N_active = ((r->N_active==SIZE_MAX)?r->N:r->N_active);
        // No potential energy between test particles
        // TODO: Make work with map
        if (i<N_active || j<N_active)
        {
            double x = pi->x - pj->x;
            double y = pi->y - pj->y;
            double z = pi->z - pj->z;
            double _r = sqrt(x*x + y*y + z*z);

            Ei += - r->G*pi->m*pj->m/_r;
        }
    }

    // Merge by conserving mass, volume and momentum
    pi->vx = (pi->vx*pi->m + pj->vx*pj->m)*invmass;
    pi->vy = (pi->vy*pi->m + pj->vy*pj->m)*invmass;
    pi->vz = (pi->vz*pi->m + pj->vz*pj->m)*invmass;
    pi->x  = (pi->x*pi->m + pj->x*pj->m)*invmass;
    pi->y  = (pi->y*pi->m + pj->y*pj->m)*invmass;
    pi->z  = (pi->z*pi->m + pj->z*pj->m)*invmass;
    pi->m  = pi->m + pj->m;
    pi->r  = cbrt(pi->r*pi->r*pi->r + pj->r*pj->r*pj->r);


    // Keeping track of energy offset
    if(r->track_energy_offset)
    {
        double vx = pi->vx;
        double vy = pi->vy;
        double vz = pi->vz;
        Ef += 0.5*pi->m*(vx*vx + vy*vy + vz*vz);
        r->energy_offset += Ei - Ef;
    }

    return swap ? REB_COLLISION_RESOLVE_OUTCOME_REMOVE_P1 : REB_COLLISION_RESOLVE_OUTCOME_REMOVE_P2; // Remove particle with higher index
}

