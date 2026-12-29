/**
 * @file    freuquency_analysis.c
 * @brief   Functions to perform a frequency analysis of time series data.
 * @author  Hanno Rein <hanno@hanno-rein.de>
 * @details This file implements the Modified Fourier Transform of Laskar (1988)
 *          and the Frequency Modified Fourier Transform of Sidlichovsky and 
 *          Nesvorny (1996). See:
 *          https://ui.adsabs.harvard.edu/abs/1988A%26A...198..341L/abstract
 *          https://ui.adsabs.harvard.edu/abs/1990Icar...88..266L/abstract
 *          https://ui.adsabs.harvard.edu/abs/1996CeMDA..65..137S/abstract
 *          Given a quasi-periodic complex signal X + iY, the algorithm
 *          estimates the frequencies (f_j), amplitudes (A_j) and phases
 *          (psi_j) in its decomposition:
 *          X(t) + iY(t) = Sum_j=1^N [ A_j * exp i (f_j * t + psi_j) ]  
 *          This code is based on David Nesvorny's code which can be found
 *          at https://www2.boulder.swri.edu/~davidn/fmft/fmft.html
 * 
 * @section LICENSE
 * Copyright (c) 2025 Hanno Rein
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


#define FMFT_TOL 1.0e-10  /* MFT NOMINAL PRECISION */
#define FMFT_NEAR 0.      /* MFT OVERLAP EXCLUSION PARAMETER */
#define FMFT_MAX_REMOVE 64/* MFT MAXIMUM NUMBER OF FREQUENCY TO REMOVE FROM SIGNAL BEFORE GIVING UP */

#include <algorithm>
#include <print>
#include <stdio.h>
#include <math.h>
#include "rebound.h"
#include "rebound_internal.h"
#include "frequency_analysis.h"

void Tfrequency::window(double *x, double *y, double *xdata, double *ydata, size_t ndata) 
{  
    // Hanning window
    for(size_t j=0;j<ndata;j++) 
    {
        double window = (1. - cos(2.0 * std::numbers::pi*j / (ndata-1)))*0.5;
        x[j] = xdata[j]*window;
        y[j] = ydata[j]*window;
    }
}

void Tfrequency::power(double *powsd, double *x, double *y, size_t ndata)
{
    /* REARRANGES DATA FOR THE FAST FOURIER TRANSFORM, 
       CALLS FFT AND RETURNS POWER SPECTRAL DENSITY */
    std::vector<double> z(2 * ndata);
    for(size_t j=0;j<ndata;j++)
    {
        z[2*j] = x[j];
        z[2*j+1] = y[j];
    }
    four1(z.data(), ndata);
    for(size_t j=0;j<ndata;j++)
    {
        powsd[j] = z[2*j]*z[2*j] + z[2*j+1]*z[2*j+1];
    }
    z.clear();
}

void Tfrequency::four1(double* data, size_t nn)
{
    /* data[1..2*nn] replaces by DFS, nn must be a power of 2 */
    size_t n;

    n=nn<<1;
    size_t j=0;
    for(size_t i=0;i<n-1;i+=2)
    { 
        /* bit-reversal section */
        if(j>i)
        {
            double t = data[j];
            data[j] = data[i];
            data[i] = t;
            t = data[j+1];
            data[j+1] = data[i+1];
            data[i+1] = t;
        }
        size_t m=n>>1;
        while(m>=2 && j+1>m)
        {
            j-=m;
            m>>=1;
        }
        j+=m;
    }
    /* Danielson-Lanczos section */
    size_t mmax=2;
    while(n>mmax)
    { 
        /* outer ln nn loop */
        size_t istep=mmax<<1;
        double theta=2.0 * std::numbers::pi/mmax; /* initialize */
        double wtemp=sin(0.5*theta);
        double wpr=-2.0*wtemp*wtemp;
        double wpi=sin(theta);
        double wr=1.0;
        double wi=0.0;
        for(size_t m=0;m<mmax;m+=2)
        { 
            /* two inner loops */
            for(size_t i=m;i<n;i+=istep)
            {
                j=i+mmax; /* D-L formula */
                double tempr=wr*data[j]-wi*data[j+1];
                double tempi=wr*data[j+1]+wi*data[j];
                data[j]=data[i]-tempr;
                data[j+1]=data[i+1]-tempi;
                data[i]+=tempr;
                data[i+1]+=tempi;
            }
            wr=(wtemp=wr)*wpr-wi*wpi+wr; /* trig. recurrence */
            wi=wi*wpr+wtemp*wpi+wi;
        }
        mmax=istep;
    }
}

void Tfrequency::phifun(double *xphi, double *yphi, double freq, double* xdata, double* ydata, size_t n)
{
    /* COMPUTES THE FUNCTION PHI */   
    std::vector<double> xdata2(2 * n);
    std::vector<double> ydata2(2 * n);

    xdata2[0] = xdata[0] / 2; ydata2[0] = ydata[0] / 2;
    xdata2[n-1] = xdata[n-1] / 2; ydata2[n-1] = ydata[n-1] / 2;

    for(size_t i=1;i<n-1;i++)
    {
        xdata2[i] = xdata[i];
        ydata2[i] = ydata[i];
    }

    size_t nn = n;
    while(nn != 1)
    {
        nn = nn / 2;
        double c = cos(-freq*nn);
        double s = sin(-freq*nn);

        for(size_t i=0;i<nn;i++)
        {
            size_t j=i+nn;
            xdata2[i] += c*xdata2[j] - s*ydata2[j];
            ydata2[i] += c*ydata2[j] + s*xdata2[j];
        }
    }

    *xphi = 2*xdata2[0] / (n-1);
    *yphi = 2*ydata2[0] / (n-1);

    xdata2.clear();
    ydata2.clear();
}
