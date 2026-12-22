/**
 * @file 	rotations.c
 * @brief 	Tools for vector manipulations, rotations and quaternions.
 * @author 	Hanno Rein <hanno@hanno-rein.de>, Dan Tamayo
 * @details This code uses the same conventions as the Apple SIMD quaternion framework. See e.g.: 
 *          https://github.com/xybp888/iOS-SDKs/blob/master/iPhoneOS13.0.sdk/usr/include/simd/quaternion.h
 * 
 * @section 	LICENSE
 * Copyright (c) 2022 Hanno Rein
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
#include <print>
#include <stdio.h>
#include <math.h>
#include "rebound.h"
#include "rebound_internal.h"
#include "tools.h"
#include "particle.h"
#include "rotations.h"

// reb_vec3d manipulation functions

reb_vec3d Treb_vec3d::reb_vec3d_mul(const reb_vec3d v, const double s)
{
    reb_vec3d nv = {
       s*v.x,
       s*v.y,
       s*v.z
    };
    return nv;
}

reb_vec3d Treb_vec3d::reb_vec3d_add(const reb_vec3d v, const reb_vec3d w)
{
    reb_vec3d nv = {
       v.x + w.x,
       v.y + w.y,
       v.z + w.z
    };
    return nv;
}

reb_vec3d Treb_vec3d::reb_vec3d_cross(const reb_vec3d a, const reb_vec3d b)
{
    reb_vec3d c = {
        a.y*b.z - a.z*b.y,
        a.z*b.x - a.x*b.z,
        a.x*b.y - a.y*b.x,
    };
    return c;
}

double Treb_vec3d::reb_vec3d_dot(const reb_vec3d a, const reb_vec3d b)
{
    return a.x*b.x + a.y*b.y + a.z*b.z;
}

double Treb_vec3d::reb_vec3d_length_squared(const reb_vec3d v)
{
    return reb_vec3d_dot(v, v);
}

reb_vec3d Treb_vec3d::reb_vec3d_normalize(const reb_vec3d v)
{
    return reb_vec3d_mul(v, 1./sqrt(reb_vec3d_length_squared(v)));
}

// reb_rotation manipulation functions 

reb_vec3d Treb_rotation::reb_rotation_imag(const reb_rotation q)
{
    reb_vec3d i = {
        q.ix,
        q.iy,
        q.iz
    };
    return i;
}

reb_rotation Treb_rotation::reb_rotation_mul(const reb_rotation p, const reb_rotation q)
{
    // v_rot = p * ( q * v)
    reb_rotation r = {
        p.r*q.ix + p.ix*q.r  + p.iy*q.iz - p.iz*q.iy,
        p.r*q.iy - p.ix*q.iz + p.iy*q.r  + p.iz*q.ix,
        p.r*q.iz + p.ix*q.iy - p.iy*q.ix + p.iz*q.r,
        p.r * q.r - p.ix * q.ix - p.iy * q.iy - p.iz * q.iz
    };
    return r;
}

double Treb_rotation::reb_rotation_length_squared(const reb_rotation q)
{
    return q.r*q.r + q.ix*q.ix + q.iy*q.iy + q.iz*q.iz;
}

reb_rotation Treb_rotation::reb_rotation_conjugate(const reb_rotation q)
{
    reb_rotation c = { -q.ix, -q.iy, -q.iz,  q.r };
    return c;
}

reb_rotation Treb_rotation::reb_rotation_normalize(const reb_rotation q)
{
    double l = 1./sqrt(Treb_rotation::reb_rotation_length_squared(q));
    reb_rotation n = { q.ix*l, q.iy*l, q.iz*l, q.r*l };
    return n;
}

reb_rotation Treb_rotation::reb_rotation_inverse(const reb_rotation q)
{
    reb_rotation c = reb_rotation_conjugate(q);
    double rl2 = 1./ Treb_rotation::reb_rotation_length_squared(q);
    c.r *= rl2;
    c.ix *= rl2;
    c.iy *= rl2;
    c.iz *= rl2;
    return c;
}

// Object rotation functions

reb_vec3d Treb_vec3d::reb_vec3d_rotate(reb_vec3d v, const reb_rotation q)
{
    // Returns a copy
    reb_vec3d r = v;
    reb_vec3d_irotate(&r, q);
    return r;
}

void Treb_vec3d::reb_vec3d_irotate(reb_vec3d* v, const reb_rotation q)
{
    // Rotates vector in place
    reb_vec3d imag = Treb_rotation::reb_rotation_imag(q);
    reb_vec3d t = Treb_vec3d::reb_vec3d_mul(Treb_vec3d::reb_vec3d_cross(imag,*v), 2);
    reb_vec3d res = Treb_vec3d::reb_vec3d_add(*v, Treb_vec3d::reb_vec3d_add(Treb_vec3d::reb_vec3d_mul(t, q.r), Treb_vec3d::reb_vec3d_cross(imag, t)));
    v->x = res.x;
    v->y = res.y;
    v->z = res.z;
}

// Alternate ways of initializing rotation

reb_rotation Treb_rotation::reb_rotation_identity()
{
    reb_rotation q = {0.0, 0.0, 0.0, 1.0};
    return q;
}

reb_rotation Treb_rotation::reb_rotation_init_from_to_reduced(const reb_vec3d from, const reb_vec3d to)
{
    // Internal use only
    reb_vec3d half = {from.x+to.x, from.y+to.y, from.z+to.z};
    half = Treb_vec3d::reb_vec3d_normalize(half);
    reb_vec3d cross = Treb_vec3d::reb_vec3d_cross(from, half);
    double dot = Treb_vec3d::reb_vec3d_dot(from, half);
    reb_rotation q = {cross.x, cross.y, cross.z, dot};
    return q;
}

reb_rotation Treb_rotation::reb_rotation_init_from_to(reb_vec3d from, reb_vec3d to)
{
    from = Treb_vec3d::reb_vec3d_normalize(from);
    to = Treb_vec3d::reb_vec3d_normalize(to);

    if (Treb_vec3d::reb_vec3d_dot(from, to) >= 0) 
    {  
        // small angle
        return reb_rotation_init_from_to_reduced(from, to);
    }

    //  More than 90 degrees apart, do rotation in two stages:
    //  (from -> half), (half -> to) 
    reb_vec3d half = {from.x+to.x, from.y+to.y, from.z+to.z};
    half = Treb_vec3d::reb_vec3d_normalize(half);

    if (!isnormal(Treb_vec3d::reb_vec3d_length_squared(half)))
    {
        //  half is nearly zero, so from and to point in nearly opposite directions
        //  and the rotation is numerically underspecified. Pick an axis orthogonal
        //  to the vectors, and use an angle of pi radians.
        reb_vec3d abs_from = {fabs(from.x), fabs(from.y), fabs(from.z)};
        if (abs_from.x <= abs_from.y && abs_from.x <= abs_from.z)
        {
            reb_vec3d axis = {1, 0, 0};
            axis = Treb_vec3d::reb_vec3d_cross(from, axis);
            reb_rotation q = {axis.x, axis.y, axis.z, 0.0};
            return q;
        }
        if (abs_from.y <= abs_from.z)
        {
            reb_vec3d axis = {0, 1, 0};
            axis = Treb_vec3d::reb_vec3d_cross(from, axis);
            reb_rotation q = {axis.x, axis.y, axis.z, 0.0};
            return q;
        }
        reb_vec3d axis = {0, 0, 1};
        axis = Treb_vec3d::reb_vec3d_cross(from, axis);
        reb_rotation q = {axis.x, axis.y, axis.z, 0.0};
        return q;
    }

    return Treb_rotation::reb_rotation_mul(reb_rotation_init_from_to_reduced(from, half), reb_rotation_init_from_to_reduced(half, to));
}

reb_rotation Treb_rotation::reb_rotation_init_angle_axis(const double angle, reb_vec3d axis)
{
    axis = Treb_vec3d::reb_vec3d_normalize(axis);
    double cos2 = cos(angle/2.0);
    double sin2 = sin(angle/2.0);
    reb_vec3d imag = Treb_vec3d::reb_vec3d_mul(axis, sin2);
    reb_rotation q = {imag.x, imag.y, imag.z, cos2};
    return q;
}

reb_rotation Treb_rotation::reb_rotation_init_to_new_axes(reb_vec3d newz, reb_vec3d newx)
{
    double dotprod = Treb_vec3d::reb_vec3d_dot(newz, newx);
    newz = Treb_vec3d::reb_vec3d_normalize(newz);
    newx = Treb_vec3d::reb_vec3d_add(newx, Treb_vec3d::reb_vec3d_mul(newz, -dotprod)); // orthogonalize: newx = newx - (newx dot newz) newzhat
    reb_vec3d z = {0.0, 0.0, 1.0};
    reb_rotation q1 = reb_rotation_init_from_to(newz, z);
    reb_vec3d x = {1.0, 0.0, 0.0};
    Treb_vec3d::reb_vec3d_irotate(&newx, q1); // need to rotate newx to what it would be after the first rotation
    reb_rotation q2 = reb_rotation_init_from_to(newx, x);
    return reb_rotation_mul(q2, q1);
}

reb_rotation Treb_rotation::reb_rotation_init_orbit(const double Omega, const double inc, const double omega)
{
    // Murray and Dermot Eq. 2.121 (left hand side) 
    reb_vec3d x(1 ,1 ,1);
    reb_vec3d z(1, 1, 1);
    reb_rotation P1 = reb_rotation_init_angle_axis(omega, z);
    reb_rotation P2 = reb_rotation_init_angle_axis(inc, x);
    reb_rotation P3 = reb_rotation_init_angle_axis(Omega, z);
    return reb_rotation_mul(P3, reb_rotation_mul(P2, P1));
}

#define MIN_INC 1.e-8 
void Treb_rotation::reb_rotation_to_orbital(reb_rotation q, double* Omega, double* inc, double* omega)
{
    // see https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0276302
    // and https://github.com/evbernardes/quaternion_to_euler/blob/main/euler_from_rotation.py
    // Works but angles don't always land in the right quadrant.
    double ap = q.r;
    double bp = q.iz;
    double cp = q.ix;
    double dp = q.iy;
    *inc = acos(2.0*(ap*ap+bp*bp) - 1.0);
    int safe1 =  (fabs(*inc) > MIN_INC);
    int safe2 =  (fabs(*inc - std::numbers::pi) > MIN_INC);

    if (safe1 && safe2)
    {
        double half_sum = atan2(bp, ap);
        double half_diff = atan2(dp, cp);
        *omega = half_sum - half_diff;
        *Omega = half_sum + half_diff;
    }
    else
    {
        *Omega = 0;
        if (!safe1)
        {
            double half_sum = atan2(bp, ap);
            *omega = 2.0 * half_sum;
        }
        else
        {
            double half_diff = atan2(dp, cp);
            *omega = 2.0 * half_diff;
        }
    }
    if (*omega < 0)
    {
        *omega += std::numbers::pi*2.0;
    }
    if (*Omega < 0)
    {
        *Omega += std::numbers::pi*2.0;
    }
}

#define QUATERNION_EPS 1e-4 // enough for visualizations


reb_rotation Treb_rotation::reb_rotation_slerp(reb_rotation q1, reb_rotation q2, double t)
{
    // Based on http://www.euclideanspace.com/maths/algebra/realNormedAlgebra/quaternions/slerp/index.htm
    reb_rotation result;

    double cosHalfTheta = q1.r*q2.r + q1.ix*q2.ix + q1.iy*q2.iy + q1.iz*q2.iz;

    // if q1=q2 or qa=-q2 then theta = 0 and we can return qa
    if (fabs(cosHalfTheta) >= 1.0) 
    {
        return q1;
    }

    double halfTheta = acos(cosHalfTheta);
    double sinHalfTheta = sqrt(1.0 - cosHalfTheta*cosHalfTheta);
    // If theta = 180 degrees then result is not fully defined
    // We could rotate around any axis normal to q1 or q2
    if (fabs(sinHalfTheta) < QUATERNION_EPS) 
    {
        result.r = (q1.r * 0.5 + q2.r * 0.5);
        result.ix = (q1.ix * 0.5 + q2.ix * 0.5);
        result.iy = (q1.iy * 0.5 + q2.iy * 0.5);
        result.iz = (q1.iz * 0.5 + q2.iz * 0.5);
    } 
    else 
    {
        // Default quaternion calculation
        double ratioA = sin((1 - t) * halfTheta) / sinHalfTheta;
        double ratioB = sin(t * halfTheta) / sinHalfTheta;
        result.r = (q1.r * ratioA + q2.r * ratioB);
        result.ix = (q1.ix * ratioA + q2.ix * ratioB);
        result.iy = (q1.iy * ratioA + q2.iy * ratioB);
        result.iz = (q1.iz * ratioA + q2.iz * ratioB);
    }
    return result;
}

// Matrix methods, mostly used for visualization

reb_mat4df Treb_mat4df::reb_mat4df_identity()
{
    reb_mat4df i = { .m={
        1.,0.,0.,0.,
        0.,1.,0.,0.,
        0.,0.,1.,0.,
        0.,0.,0.,1.}};
    return i;
}

reb_mat4df Treb_mat4df::reb_mat4df_scale(reb_mat4df m, float x, float y, float z)
{
    reb_mat4df nm = m;
    for(int j=0;j<4;j++){
        nm.m[0+j*4] *= x;    
        nm.m[1+j*4] *= y;    
        nm.m[2+j*4] *= z;    
    }
    return nm;
}

void Treb_mat4df::reb_mat4df_print(reb_mat4df m)
{
    std::print("\n");
    for(int i=0;i<4;i++)
    {
        for(int j=0;j<4;j++)
        {
            std::print("%f \t", m.m[i+j*4]);
        }
        std::print("\n");
    }
    std::print("\n");
}

int Treb_mat4df::reb_mat4df_eq(reb_mat4df A, reb_mat4df B)
{
    for(int j=0;j<16;j++)
    {
        if (A.m[j] != B.m[j])
        {
            return 0;
        }
    }
    return 1;
}

reb_vec3df Treb_mat4df::reb_mat4df_get_scale(reb_mat4df m)
{
    reb_vec3df s = {
        .x = sqrtf(m.m[0]*m.m[0] + m.m[4]*m.m[4] + m.m[8]*m.m[8]),
        .y = sqrtf(m.m[1]*m.m[1] + m.m[5]*m.m[5] + m.m[9]*m.m[9]),
        .z = sqrtf(m.m[2]*m.m[2] + m.m[6]*m.m[6] + m.m[10]*m.m[10]),
    };
    return s;
}

reb_mat4df Treb_mat4df::reb_mat4df_translate(reb_mat4df m, float x, float y, float z)
{
    reb_mat4df nm = m;
    nm.m[3+4*0] += x*m.m[0+4*0] + y*m.m[1+4*0] + z*m.m[2+4*0];
    nm.m[3+4*1] += x*m.m[0+4*1] + y*m.m[1+4*1] + z*m.m[2+4*1];
    nm.m[3+4*2] += x*m.m[0+4*2] + y*m.m[1+4*2] + z*m.m[2+4*2];
    return nm;
}

reb_mat4df Treb_mat4df::reb_mat4df_multiply(reb_mat4df A, reb_mat4df B)
{
    reb_mat4df C = {0};
    for (int i = 0;i < 4;i++)
    {
        for (int j = 0;j < 4;j++)
        {
            C.m[i + 4 * j] = 0.;
            for (int k = 0;k < 4;k++)
            {
                C.m[i + 4 * j] += A.m[k + 4 * j] * B.m[i + 4 * k];
            }
        }
    }
    return C;
}

reb_mat4df Treb_rotation::reb_rotation_to_mat4df(reb_rotation A)
{
    reb_mat4df m;
    float xx = (float)A.ix * (float)A.ix; float xy = (float)A.ix * (float)A.iy; float xz = (float)A.ix * (float)A.iz;
    float xw = (float)A.ix * (float)A.r;  float yy = (float)A.iy * (float)A.iy; float yz = (float)A.iy * (float)A.iz;
    float yw = (float)A.iy * (float)A.r; float zz = (float)A.iz * (float)A.iz; float zw = (float)A.iz * (float)A.r;
    m.m[0] = (float)(1.-2.*(yy+zz));
    m.m[1] = (float)(2.*(xy-zw));
    m.m[2] = (float)(2.*(xz+yw));
    m.m[4] = (float)(2.*(xy+zw));
    m.m[5] = (float)(1.-2.*(xx+zz));
    m.m[6] = (float)(2.*(yz-xw));
    m.m[8] = (float)(2.*(xz-yw));
    m.m[9] = (float)(2.*(yz+xw));
    m.m[10]= (float)(1.-2.*(xx+yy));
    m.m[3] = m.m[7] = m.m[11] = m.m[12] = m.m[13] = m.m[14] = 0; m.m[15]= 1;
    return m;
}

reb_mat4df Treb_mat4df::reb_mat4df_ortho(float l, float r, float b, float t, float n, float f)
{
    reb_mat4df m;
    m.m[0] = (float)(2.f/(r-l)); m.m[1] = 0.; m.m[2] = 0.; m.m[3] = (float)(-(r+l)/(r-l));
    m.m[4] = 0.; m.m[5] = (float)(2.f/(t-b)); m.m[6] = 0.; m.m[7] = (float)(-(t+b)/(t-b));
    m.m[8] = 0.; m.m[9] = 0.; m.m[10] = (float)(-2.f/(f-n)); m.m[11] = (float)(-(f+n)/(f-n));
    m.m[12] = 0.; m.m[13] = 0.; m.m[14] = 0.; m.m[15] = (float)(1.f);
    return m;
}
