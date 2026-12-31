/**
 * @file    transformations.h
 * @brief   Transformations back and forth between various coordinate systems
 * @author  Hanno Rein <hanno@hanno-rein.de>
 *
 * @section LICENSE
 * Copyright (c) 2017 Hanno Rein, Dan Tamayo.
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

#ifndef _TRANSFORMATIONS_H
#define _TRANSFORMATIONS_H

class Ttransformations
{
public:
	// Jacobi
	static void reb_transformations_inertial_to_jacobi_posvel(reb_particle* particles, reb_particle *p_j, reb_particle *p_mass, const size_t N, const size_t N_active); // p_mass: Should be the same particles array as ps for real particles. If passing variational particles in ps, p_mass should be the corresponding array of real particles.
	static void reb_transformations_inertial_to_jacobi_posvelacc(const reb_particle* const particles, reb_particle* const p_j, const reb_particle* const p_mass, const size_t N, const size_t N_active);
	static void reb_transformations_inertial_to_jacobi_acc(const reb_particle* const particles, reb_particle* const p_j, const reb_particle* const p_mass, const size_t N, const size_t N_active);
	static void reb_transformations_jacobi_to_inertial_posvel(reb_particle* const particles, const reb_particle* const p_j, const reb_particle* const p_mass, const size_t N, const size_t N_active);
	static void reb_transformations_jacobi_to_inertial_pos(reb_particle* const particles, const reb_particle* const p_j, const reb_particle* const p_mass, const size_t N, const size_t N_active);
	static void reb_transformations_jacobi_to_inertial_acc(reb_particle* const particles, const reb_particle* const p_j, const reb_particle* const p_mass, const size_t N, const size_t N_active);


	// Democratic heliocentric coordinates
	static void reb_transformations_inertial_to_democraticheliocentric_posvel(const reb_particle* const particles, reb_particle* const p_h, const size_t N, const size_t N_active);
	static void reb_transformations_democraticheliocentric_to_inertial_pos(reb_particle* const particles, const reb_particle* const p_h, const size_t N, const size_t N_active);
	static void reb_transformations_democraticheliocentric_to_inertial_posvel(reb_particle* const particles, const reb_particle* const p_h, const size_t N, const size_t N_active);

	// WHDS
	static void reb_transformations_inertial_to_whds_posvel(const reb_particle* const particles, reb_particle* const p_h, const size_t N, const size_t N_active);
	static void reb_transformations_whds_to_inertial_pos(reb_particle* const particles, const reb_particle* const p_h, const size_t N, const size_t N_active);
	static void reb_transformations_whds_to_inertial_posvel(reb_particle* const particles, const reb_particle* const p_h, const size_t N, const size_t N_active);

	// Barycentric coordinates
	static void reb_transformations_inertial_to_barycentric_posvel(const reb_particle* const particles, reb_particle* const p_b, const size_t N, const size_t N_active);
	static void reb_transformations_barycentric_to_inertial_pos(reb_particle* const particles, const reb_particle* const p_b, const size_t N, const size_t N_active);
	static void reb_transformations_barycentric_to_inertial_posvel(reb_particle* const particles, const reb_particle* const p_b, const size_t N, const size_t N_active);
	static void reb_transformations_inertial_to_barycentric_acc(const reb_particle* const particles, reb_particle* const p_b, const size_t N, const size_t N_active);
	static void reb_transformations_barycentric_to_inertial_acc(reb_particle* const particles, const reb_particle* const p_b, const size_t N, const size_t N_active);

};
#endif
