/**
 * @file 	tools.h
 * @brief 	Tools for creating distributions.
 * @author 	Hanno Rein <hanno@hanno-rein.de>
 * 
 * @section 	LICENSE
 * Copyright (c) 2011 Hanno Rein, Shangfei Liu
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
#ifndef TOOLS_H
#define TOOLS_H

#include <stdint.h>
#include "rebound.h"

class Treb_tools
{
public:
	/**
	 * @brief Returns deltad/delta
	 * @details Note, there is a typo in Gozdziewski et al 2001.
	 * @param r REBOUND simulation to be considered.
	 */
	static double reb_tools_megno_deltad_delta(reb_simulation* const r);

	/**
	 * @brief Update MEGNO after a successful timestep by adding dY (=ddelta/delta*dt_done)
	 * @param r REBOUND simulation to be considered.
	 * @param dY Increment for MEGNO Y
	 */
	static void reb_tools_megno_update(reb_simulation* r, double dY, double dt_done);

	/**
	 * @brief Init random number generator based on time and process id.
	 */
	static unsigned int reb_tools_get_rand_seed();

	/**
	 * @brief Convert angles for orbit routines
	 */
	static double reb_M_to_E(double e, double M);

	/**
	 * @brief Kepler solver in Pal coordinates
	 */
	static void reb_tools_solve_kepler_pal(double h, double k, double lambda, double* p, double* q);

	/**
	 * @brief Convert particle to Pal coordinates
	 */
	static void reb_tools_particle_to_pal(double G, reb_particle p, reb_particle primary, double* a, double* lambda, double* k, double* h, double* ix, double* iy);

	// Returns the Jacobi center of mass for a given particle. Used by python. Particle needs to be in a simulation.
	static reb_particle reb_simulation_jacobi_com(reb_particle* p);

public:
	//Returns the hash for a given string. 
	static uint32_t reb_hash(const char* str);
	// Returns the angle f wrapped in the interval from 0 to 2*pi
	static double reb_mod2pi(double f);
	// Calculates right quadrant for acos(num/denom) using a disambiguator that is < 0 when acos in the range (0, -pi)
	static double acos2(double cosine, double disambiguator);
};

#endif 	// TOOLS_H
