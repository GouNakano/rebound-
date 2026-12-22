/**
 * @file    frequency_analysis.c
 * @brief   Functions for the FMFT algorithm.
 * @author  Hanno Rein <hanno@hanno-rein.de>
 * 
 * @section LICENSE
 * Copyright (c) 2026 Hanno Rein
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
#ifndef _FMFT_H
#define _FMFT_H

 // Functions for Frequency Analysis, MFT, FMFT
enum REB_FREQUENCY_ANALYSIS_TYPE {
    REB_FREQUENCY_ANALYSIS_MFT = 0,
    REB_FREQUENCY_ANALYSIS_FMFT = 1,
    REB_FREQUENCY_ANALYSIS_FMFT2 = 2,
};

class Tfrequency
{
private:
    static void   window(double* x, double* y, double* xdata, double* ydata, size_t ndata);
    static void   power(double* powsd, double* x, double* y, size_t ndata);
    static void   four1(double* data, size_t n);
    static double bracket(double* powsd, size_t ndata);
    static double golden(double centerf, double width, double* x, double* y, size_t ndata);
    static void   phifun(double* xphi, double* yphi, double freq, double* xdata, double* ydata, size_t n);
    static double phisqr(double freq, double* xdata, double* ydata, size_t ndata);
    static void   amph(double* amp, double* phase, double freq, double* xdata, double* ydata, size_t ndata);
    static void   sort3(size_t n, double* ra, double* rb, double* rc, double* rd);
    //static int    compare_amp(const void* a, const void* b);
public:
    // Returns 0 on success
    static int reb_frequency_analysis(double* output, size_t nfreq, double minfreq, double maxfreq, enum REB_FREQUENCY_ANALYSIS_TYPE type, double* input, size_t ndata);
};

#endif // _FMFT_H
