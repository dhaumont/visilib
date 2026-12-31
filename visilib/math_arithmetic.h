/*
Visilib, an open source library for exact visibility computation.
Copyright(C) 2021 by Denis Haumont

This file is part of Visilib.

Visilib is free software : you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

Visilib is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with Visilib. If not, see <http://www.gnu.org/licenses/>
*/

#pragma once

#include <algorithm>
#include <array>
#include <vector>
#include <limits>
#include <math.h>
#include <float.h>

#include "visilib_core.h"

namespace visilib
{
    template<class S>
    class MathVector3_;

    /** @brief Wrapper for elementary arithmetic operations, allowing to use exact arithmetic operations.*/

    template<class S>
    class MathArithmetic
    {
    public:

        /** @brief Tests if the two numbers x and y have the same sign.*/
        static bool isSameSign(double x, double y)
        {
            return std::signbit(x) == std::signbit(y);
        }

        /** @brief Compute the axis aligned bounding box of a set of points.*/
        static void getMinMax(const std::vector<MathVector3_<S> >& aPoints, MathVector3_<S>& aMin, MathVector3_<S>& aMax);

        /** @brief Compute the axis aligned bounding box of a set of points.*/
        static void getMinMax(const S* aPoints, size_t pointCount, MathVector3_<S>& aMin, MathVector3_<S>& aMax);

        /** @brief Compute the absolute value of the number a.*/
        static S getAbs(S a);

        /** @brief Compute the square root of a.*/
        static S getSqrt(S a);

        /** @brief Tolerance value.*/
        static S Tolerance();

        /** @brief Tolerance value when clipping a polygon.*/
        static S GuardBandClipping();

        static inline int bitsCount();

        static inline int validDecimalsCount();
        /** @brief Test is a point is finite (not a NaN).*/
        static bool isFinite(S a);

        /** @brief Test is a vector is finite (not containing NaN).*/
        static bool isFinite(MathVector3_<S> a);

        static double to_double(const S& a);
        static S getRandom();

        /** @brief Append the real roots of a t^2 + 2 b t + c = 0 to roots (the half coefficient b keeps the discriminant b^2 - a c).

        Coefficients within the tolerance of zero are taken as zero: a vanishing a leaves the linear root -c / 2b, a vanishing
        discriminant the double root -b / a, appended once. Return the number of roots appended (0, 1 or 2). */
        static size_t solveHalfQuadratic(const S& a, const S& b, const S& c, const S& tolerance, std::vector<S>& roots);

        /** @brief Polish a root t of a t^2 + 2 b t + c = 0 by Newton-Raphson iterations, until the value is below aResidual.*/
        static S refineHalfQuadraticRoot(const S& a, const S& b, const S& c, S t, const S& aResidual, int maxIterations = 20);

        /** @brief The singular value decomposition A = U diag(sigma) V^T of the matrix A of N columns whose rows are
        aRows, by one-sided Jacobi (Hestenes) rotations: pairs of columns are rotated until all are orthogonal, V
        accumulating the rotations. The decomposition is that of A itself, not of its normal matrix A^T A, so the small
        singular values keep their accuracy (those of A^T A have its squared condition).

        aRows is overwritten with A V = U diag(sigma). The singular values are returned in aSigma in decreasing order, and
        the columns of aV (aV[row][column]) in the same order: the last one spans the least squares null space of A.
        A pair of columns is left alone when their dot product is below 1e-15 times the product of their norms, or when one
        of them is null up to rounding: its norm is below 1e-15 times that of A. Such a column (A has not the full rank) is
        rounding noise, never orthogonal to the others up to that relative threshold: without the second test, all the
        sweeps would be done. A handful is enough otherwise.

        Return the number of sweeps done, the last one without any rotation: maxSweeps at most.*/
        template<size_t N>
        static int getSingularValueDecomposition(std::vector<std::array<S, N>>& aRows, std::array<std::array<S, N>, N>& aV, std::array<S, N>& aSigma, int maxSweeps = 60);
    };
    template <> inline int MathArithmetic<double>::validDecimalsCount()  { return std::numeric_limits<double>::digits10 + 1; }
    template <> inline int MathArithmetic<float>::validDecimalsCount()  { return std::numeric_limits<float>::digits10 + 1; }
#ifdef ENABLE_LEDA
    template <> inline int MathArithmetic<MathLedaReal>::validDecimalsCount()  { return 200; }
#endif
#ifdef ENABLE_MPFR
    template <> inline int MathArithmetic<MathMpfr>::validDecimalsCount()  { return 200; }
#endif
#ifdef ENABLE_GMP
    template <> inline int MathArithmetic<MathGmpFloat>::validDecimalsCount()  { return 200; }
#endif

    template<> inline double MathArithmetic<double>::Tolerance() { return  1e-11; }
    template<> inline float MathArithmetic<float>::Tolerance() { return 1e-6f; }
#ifdef ENABLE_LEDA
    template<> inline MathLedaReal MathArithmetic<MathLedaReal>::Tolerance() 
    {
       int basis(10.0);
       int precision(MathArithmetic<MathLedaReal>::validDecimalsCount()-1);
       return pow(basis, -precision);
    }
#endif
#ifdef ENABLE_GMP
    template<> inline MathGmpFloat MathArithmetic<MathGmpFloat>::Tolerance()
    {
       int basis(10.0);
       int precision(MathArithmetic<MathGmpFloat>::validDecimalsCount()-1);
       return pow(basis, -precision);
    }
    /* The rationals are exact: a value is zero or it is not, and nothing is taken for zero (see MathIsExact).*/
    template<> inline MathGmpRational MathArithmetic<MathGmpRational>::Tolerance()
    {
      return  MathGmpRational(0.0);
    }
#endif
#ifdef ENABLE_MPFR
    template<> inline MathMpfr MathArithmetic<MathMpfr>::Tolerance()
    {
       int basis(10.0);
       int precision(MathArithmetic<MathMpfr>::validDecimalsCount()-1);
       return pow(basis, -precision);
    }
#endif
    template<> inline double MathArithmetic<double>::GuardBandClipping() { return 1e-12; };
    template<> inline float MathArithmetic<float>::GuardBandClipping() { return 1e-6f; };

    template<> inline double MathArithmetic<double>::getAbs(double s);
    template<> inline float MathArithmetic<float>::getAbs(float s);

    template <> inline int MathArithmetic<double>::bitsCount()  { return 64; }
    template <> inline int MathArithmetic<float>::bitsCount()  { return 32; }
#ifdef ENABLE_LEDA
    template <> inline int MathArithmetic<MathLedaReal>::bitsCount()
    {
      return 0;
    }
#endif
#ifdef ENABLE_MPFR
    template <> inline int MathArithmetic<MathMpfr>::bitsCount()
    {
      return MathMpfr::digits2bits(MathArithmetic<MathMpfr>::validDecimalsCount());
    }
#endif
#ifdef ENABLE_GMP
    template <> inline int MathArithmetic<MathGmpFloat>::bitsCount()
    {
      return MathGmpFloat::digits2bits(MathArithmetic<MathGmpFloat>::validDecimalsCount());
    }
    template <> inline int MathArithmetic<MathGmpRational>::bitsCount()
    {
      return 0;
    }
#endif
#ifdef ENABLE_LEDA
    template<> MathLedaReal MathArithmetic<MathLedaReal>::getAbs(MathLedaReal s);
#endif
#ifdef ENABLE_GMP
    template<> inline MathGmpFloat MathArithmetic<MathGmpFloat>::getAbs(MathGmpFloat s);
    template<> inline MathGmpRational MathArithmetic<MathGmpRational>::getAbs(MathGmpRational s);
#endif
#ifdef ENABLE_MPFR
    template<> inline MathMpfr MathArithmetic<MathMpfr>::getAbs(MathMpfr  s);
#endif

    template<> inline double MathArithmetic<double>::getSqrt(double s);
    template<> inline float MathArithmetic<float>::getSqrt(float s);

#ifdef ENABLE_LEDA
    template<> MathLedaReal MathArithmetic<MathLedaReal>::getSqrt(MathLedaReal s);
#endif
#ifdef ENABLE_GMP
    template<> inline MathGmpFloat MathArithmetic<MathGmpFloat>::getSqrt(MathGmpFloat  s);
#endif
#ifdef ENABLE_MPFR
    template<> inline MathMpfr MathArithmetic<MathMpfr>::getSqrt(MathMpfr s);
#endif

    template<> inline bool MathArithmetic<double>::isFinite(double s);

    template<> inline bool MathArithmetic<float>::isFinite(float s);
#ifdef ENABLE_LEDA
    template<> inline bool MathArithmetic<MathLedaReal>::isFinite(MathLedaReal s);
#endif
#ifdef ENABLE_GMP
    template<> inline bool MathArithmetic<MathGmpFloat>::isFinite(MathGmpFloat s);
    template<> inline bool MathArithmetic<MathGmpRational>::isFinite(MathGmpRational  s);
#endif
#ifdef ENABLE_MPFR
    template<> inline bool MathArithmetic<MathMpfr>::isFinite(MathMpfr s);
#endif

    template<>
    inline double MathArithmetic<double>::getAbs(double s)
    {
        return std::fabs(s);
    }

    template<>
    inline float MathArithmetic<float>::getAbs(float s)
    {
        return std::fabs(s);
    }

#ifdef ENABLE_LEDA
    template<>
    inline MathLedaReal MathArithmetic<MathLedaReal>::getAbs(MathLedaReal s)
    {
        return abs(s);
    }
#endif
#ifdef ENABLE_GMP
    template<>
    inline MathGmpFloat MathArithmetic<MathGmpFloat>::getAbs(MathGmpFloat  s)
    {
        return s.abs();
    }

    template<>
    inline MathGmpRational MathArithmetic<MathGmpRational>::getAbs(MathGmpRational s)
    {
        return s.abs();
    }
#endif
#ifdef ENABLE_MPFR
    template<>
    inline MathMpfr MathArithmetic<MathMpfr>::getAbs(MathMpfr s)
    {
        return s.abs();
    }
#endif

    template<>
    inline double MathArithmetic<double>::getSqrt(double s)
    {
        return sqrt(s);
    }

    template<>
    inline float MathArithmetic<float>::getSqrt(float s)
    {
        return sqrt(s);
    }

#ifdef ENABLE_LEDA
    template<>
    inline MathLedaReal MathArithmetic<MathLedaReal>::getSqrt(MathLedaReal s)
    {
        //return approximate_sqrt(s);0
        return sqrt(s);
    }
#endif

#ifdef ENABLE_GMP
    template<>
    inline MathGmpFloat MathArithmetic<MathGmpFloat>::getSqrt(MathGmpFloat s)
    {
        return s.sqrt();
    }
    /* No square root for the rationals: it has no exact value, and the exact arithmetics take none (the representative
    lines, the extremal stabbing lines and the normalization are built without; see MathGeometry::toRealLine).*/
#endif

#ifdef ENABLE_MPFR
    template<>
    inline MathMpfr MathArithmetic<MathMpfr>::getSqrt(MathMpfr s)
    {
        return s.sqrt();
    }
#endif

    template<>
    inline bool MathArithmetic<double>::isFinite(double s)
    {
        return isfinite(s);
    }

    template<>
    inline bool MathArithmetic<float>::isFinite(float s)
    {
        return isfinite(s);
    }

#ifdef ENABLE_LEDA
    template<>
    inline bool MathArithmetic<MathLedaReal>::isFinite(MathLedaReal s)
    {
        return true;
    }
#endif
#ifdef ENABLE_GMP
    template<>
    inline bool MathArithmetic<MathGmpFloat>::isFinite(MathGmpFloat s)
    {
        return s.isfinite();
    }
    template<>
    inline bool MathArithmetic<MathGmpRational>::isFinite(MathGmpRational s)
    {
        return s.isfinite();
    }
#endif
#ifdef ENABLE_MPFR
    template<>
    inline bool MathArithmetic<MathMpfr>::isFinite(MathMpfr s)
    {
        return s.isfinite();
    }
#endif

    template<class S>
    inline bool MathArithmetic<S>::isFinite(MathVector3_<S> a)
    {
        return isFinite(a.x) && isFinite(a.y) && isFinite(a.z);
    }

    template<class S>
    inline void  MathArithmetic<S>::getMinMax(const S* aPoints, size_t aPointCount, MathVector3_<S>& aMin, MathVector3_<S>& aMax)
    {
        const MathVector3_<S>* p = reinterpret_cast<const MathVector3_<S>*>(aPoints);
        aMin = MathVector3_<S>( FLT_MAX,  FLT_MAX,  FLT_MAX);
        aMax = MathVector3_<S>(-FLT_MAX, -FLT_MAX, -FLT_MAX);

        for (size_t i = 0; i < aPointCount; i++)
        {
            if (p[i].x < aMin.x) aMin.x = p[i].x;
            if (p[i].y < aMin.y) aMin.y = p[i].y;
            if (p[i].z < aMin.z) aMin.z = p[i].z;

            if (p[i].x > aMax.x) aMax.x = p[i].x;
            if (p[i].y > aMax.y) aMax.y = p[i].y;
            if (p[i].z > aMax.z) aMax.z = p[i].z;
        }
    }

    template<class S>
    inline void  MathArithmetic<S>::getMinMax(const std::vector<MathVector3_<S>>& aPoints, MathVector3_<S>& aMin, MathVector3_<S>& aMax)
    {
        const S* p = static_cast<const S*>(&(aPoints[0].x));
        MathArithmetic<S>::getMinMax(p, aPoints.size(), aMin, aMax);
    }

    template<>
    inline double MathArithmetic<float>::to_double(const float& v)
    {
        return double(v);
    }

    template<>
    inline double MathArithmetic<double>::to_double(const double& v)
    {
        return v;
    }
#ifdef ENABLE_LEDA
    template<>
    inline double MathArithmetic<MathLedaReal>::to_double(const MathLedaReal& v)
    {
        return v.to_double();
    }
#endif
#ifdef ENABLE_MPFR
    template<>
    inline double MathArithmetic<MathMpfr>::to_double(const MathMpfr& v)
    {
        return v.to_double();
    }
#endif
#ifdef ENABLE_GMP
    template<>
    inline double MathArithmetic<MathGmpFloat>::to_double(const MathGmpFloat& v)
    {
        return v.to_double();
    }
    template<>
    inline double MathArithmetic<MathGmpRational>::to_double(const MathGmpRational& v)
    {
        return v.to_double();
    }
#endif
#if defined(ENABLE_GMP)
    /* The lazy exact rational: the values of GMP rational, decided by intervals first (see MathLazyRational).*/
    template<> inline MathLazyRational MathArithmetic<MathLazyRational>::Tolerance()
    {
        return MathLazyRational(0.0);
    }
    template <> inline int MathArithmetic<MathLazyRational>::bitsCount()
    {
        return 0;
    }
    template<>
    inline MathLazyRational MathArithmetic<MathLazyRational>::getAbs(MathLazyRational s)
    {
        return s.abs();
    }
    template<>
    inline bool MathArithmetic<MathLazyRational>::isFinite(MathLazyRational s)
    {
        return s.isfinite();
    }
    template<>
    inline double MathArithmetic<MathLazyRational>::to_double(const MathLazyRational& v)
    {
        return v.to_double();
    }
#endif
#if defined(ENABLE_GMP)
    /* The lazy GMP float: the values of GMP float, decided by intervals first (see MathLazy). Its tolerance is a leaf
    holding that of the GMP float, compared as eagerly.*/
    template <> inline int MathArithmetic<MathLazyGmpFloat>::validDecimalsCount() { return MathArithmetic<MathGmpFloat>::validDecimalsCount(); }
    template<> inline MathLazyGmpFloat MathArithmetic<MathLazyGmpFloat>::Tolerance()
    {
        return MathLazyGmpFloat(MathArithmetic<MathGmpFloat>::Tolerance());
    }
    template <> inline int MathArithmetic<MathLazyGmpFloat>::bitsCount()
    {
        return MathArithmetic<MathGmpFloat>::bitsCount();
    }
    template<>
    inline MathLazyGmpFloat MathArithmetic<MathLazyGmpFloat>::getAbs(MathLazyGmpFloat s)
    {
        return s.abs();
    }
    template<>
    inline MathLazyGmpFloat MathArithmetic<MathLazyGmpFloat>::getSqrt(MathLazyGmpFloat s)
    {
        return s.sqrt();
    }
    template<>
    inline bool MathArithmetic<MathLazyGmpFloat>::isFinite(MathLazyGmpFloat s)
    {
        return s.isfinite();
    }
    template<>
    inline double MathArithmetic<MathLazyGmpFloat>::to_double(const MathLazyGmpFloat& v)
    {
        return v.to_double();
    }
#endif
#ifdef ENABLE_MPFR
    /* The lazy MPFR float: the values of MPFR, decided by intervals first (see MathLazy).*/
    template <> inline int MathArithmetic<MathLazyMpfr>::validDecimalsCount() { return MathArithmetic<MathMpfr>::validDecimalsCount(); }
    template<> inline MathLazyMpfr MathArithmetic<MathLazyMpfr>::Tolerance()
    {
        return MathLazyMpfr(MathArithmetic<MathMpfr>::Tolerance());
    }
    template <> inline int MathArithmetic<MathLazyMpfr>::bitsCount()
    {
        return MathArithmetic<MathMpfr>::bitsCount();
    }
    template<>
    inline MathLazyMpfr MathArithmetic<MathLazyMpfr>::getAbs(MathLazyMpfr s)
    {
        return s.abs();
    }
    template<>
    inline MathLazyMpfr MathArithmetic<MathLazyMpfr>::getSqrt(MathLazyMpfr s)
    {
        return s.sqrt();
    }
    template<>
    inline bool MathArithmetic<MathLazyMpfr>::isFinite(MathLazyMpfr s)
    {
        return s.isfinite();
    }
    template<>
    inline double MathArithmetic<MathLazyMpfr>::to_double(const MathLazyMpfr& v)
    {
        return v.to_double();
    }
#endif
    template<class S>
    inline S MathArithmetic<S>::getRandom()
    {
        return (S)rand() / (S)(RAND_MAX);
    }

    template<class S>
    inline size_t MathArithmetic<S>::solveHalfQuadratic(const S& a, const S& b, const S& c, const S& tolerance, std::vector<S>& roots)
    {
        const size_t initialSize = roots.size();

        if (a <= tolerance && a >= -tolerance)
        {
            if (b <= tolerance && b >= -tolerance)
            {
                return 0;
            }
            roots.push_back(-c / (2 * b));
            return 1;
        }

        S b_2 = b * b;
        if (a * a + b_2 + c * c <= tolerance)
        {
            return 0;
        }

        S delta = b_2 - a * c;
        if (delta <= -tolerance)
        {
            return 0;
        }
        if (delta <= tolerance)
        {
            roots.push_back(-b / a);
        }
        else
        {
            S sqrt_delta = getSqrt(delta);
            roots.push_back((-b + sqrt_delta) / a);
            roots.push_back((-b - sqrt_delta) / a);
        }
        return roots.size() - initialSize;
    }

    template<class S>
    inline S MathArithmetic<S>::refineHalfQuadraticRoot(const S& a, const S& b, const S& c, S t, const S& aResidual, int maxIterations)
    {
        // Newton-Raphson: t <- t - f(t) / f'(t), with f(t) = a t^2 + 2 b t + c and f'(t) = 2 a t + 2 b
        const S b2 = 2 * b;
        S fxn = a * t * t + b2 * t + c;
        int iter = 0;
        while (getAbs(fxn) >= aResidual && iter < maxIterations)
        {
            S at = a * t;
            fxn = at * t + b2 * t + c;
            S fdxn = 2 * at + b2;
            t = t - fxn / fdxn;
            iter++;
        }
        return t;
    }

    template<class S>
    template<size_t N>
    inline int MathArithmetic<S>::getSingularValueDecomposition(std::vector<std::array<S, N>>& aRows, std::array<std::array<S, N>, N>& aV, std::array<S, N>& aSigma, int maxSweeps)
    {
        const size_t m = aRows.size();
        std::array<std::array<S, N>, N> V;
        for (size_t a = 0; a < N; a++)
            for (size_t b = 0; b < N; b++)
                V[a][b] = a == b ? S(1) : S(0);

        // the squared norm under which a column is null: the rotations keep the norm of the matrix
        S nullNorm = 0;
        for (const std::array<S, N>& row : aRows)
            for (const S& x : row)
                nullNorm += x * x;
        nullNorm = nullNorm * S(1e-30);

        int sweepCount = 0;
        bool rotated = true;
        while (rotated && sweepCount < maxSweeps)
        {
            rotated = false;
            sweepCount++;
            for (size_t p = 0; p + 1 < N; p++)
            {
                for (size_t q = p + 1; q < N; q++)
                {
                    S alpha = 0, beta = 0, gamma = 0;
                    for (size_t r = 0; r < m; r++)
                    {
                        alpha += aRows[r][p] * aRows[r][p];
                        beta += aRows[r][q] * aRows[r][q];
                        gamma += aRows[r][p] * aRows[r][q];
                    }
                    if (alpha <= nullNorm || beta <= nullNorm || !(getAbs(gamma) > S(1e-15) * getSqrt(alpha * beta)))
                    {
                        continue;
                    }
                    rotated = true;
                    // the rotation that makes columns p and q orthogonal
                    const S zeta = (beta - alpha) / (2 * gamma);
                    const S t = (zeta >= 0 ? S(1) : S(-1)) / (getAbs(zeta) + getSqrt(1 + zeta * zeta));
                    const S c = 1 / getSqrt(1 + t * t);
                    const S sn = c * t;
                    for (size_t r = 0; r < m; r++)
                    {
                        const S x = aRows[r][p], y = aRows[r][q];
                        aRows[r][p] = c * x - sn * y;
                        aRows[r][q] = sn * x + c * y;
                    }
                    for (size_t r = 0; r < N; r++)
                    {
                        const S x = V[r][p], y = V[r][q];
                        V[r][p] = c * x - sn * y;
                        V[r][q] = sn * x + c * y;
                    }
                }
            }
        }

        // the singular values are the norms of the columns of A V
        std::array<S, N> sigma;
        for (size_t col = 0; col < N; col++)
        {
            S norm = 0;
            for (size_t r = 0; r < m; r++) norm += aRows[r][col] * aRows[r][col];
            sigma[col] = getSqrt(norm);
        }
        std::array<size_t, N> order;
        for (size_t i = 0; i < N; i++) order[i] = i;
        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return sigma[a] > sigma[b]; });
        for (size_t i = 0; i < N; i++)
        {
            aSigma[i] = sigma[order[i]];
            for (size_t r = 0; r < N; r++)
            {
                aV[r][i] = V[r][order[i]];
            }
        }
        return sweepCount;
    }

}
