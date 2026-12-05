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

#include <cmath>
#include <cstddef>
#include <vector>

namespace visilib
{
    /** @brief A small dense linear program in double precision

    maximize c . x subject to A x <= b, the variables x free, from a feasible point x0 given by the caller. The point is
    moved to the origin (y = x - x0, A y <= b - A x0, a right side that is non negative), each free variable is split
    into a positive and a negative part, and the slacks give the first basis: no first phase is needed. The pivots
    follow Bland's rule, which cannot cycle. Meant for a handful of variables and some tens of constraints (the
    Chebyshev centre of a cell, see MathGeometry::cellInradius), not for large programs.*/
    class MathLinearProgram
    {
    public:
        /** @brief Maximize c . x subject to A x <= b (A has one row per constraint, each of the size of c), from the
        feasible point x0. Returns false when the program is unbounded or the pivots run out; x is then x0.*/
        static bool maximize(const std::vector<double>& c, const std::vector<std::vector<double>>& A, const std::vector<double>& b,
                             const std::vector<double>& x0, std::vector<double>& x, size_t aMaximumPivots = 1000)
        {
            const size_t n = c.size();
            const size_t m = A.size();
            x = x0;
            if (n == 0 || x0.size() != n || b.size() != m)
            {
                return false;
            }

            /* The tableau: m rows of the constraints over 2n split variables and m slacks, then the right side; the
            last row is the objective, as reduced costs (the negated objective coefficients).*/
            const size_t columns = 2 * n + m;
            std::vector<std::vector<double>> t(m + 1, std::vector<double>(columns + 1, 0.0));
            std::vector<size_t> basis(m);
            for (size_t i = 0; i < m; i++)
            {
                double slack = b[i];
                for (size_t j = 0; j < n; j++)
                {
                    t[i][j] = A[i][j];
                    t[i][n + j] = -A[i][j];
                    slack -= A[i][j] * x0[j];
                }
                t[i][2 * n + i] = 1.0;
                // the feasible point leaves a slack of zero at worst: a rounding below it is no infeasibility
                t[i][columns] = slack > 0.0 ? slack : 0.0;
                basis[i] = 2 * n + i;
            }
            for (size_t j = 0; j < n; j++)
            {
                t[m][j] = -c[j];
                t[m][n + j] = c[j];
            }

            const double epsilon = 1e-12;
            for (size_t pivot = 0; pivot < aMaximumPivots; pivot++)
            {
                // Bland: the entering column is the first one that improves the objective
                size_t entering = columns;
                for (size_t j = 0; j < columns; j++)
                {
                    if (t[m][j] < -epsilon)
                    {
                        entering = j;
                        break;
                    }
                }
                if (entering == columns)
                {
                    // optimal: read the split variables back
                    std::vector<double> value(columns, 0.0);
                    for (size_t i = 0; i < m; i++)
                    {
                        value[basis[i]] = t[i][columns];
                    }
                    for (size_t j = 0; j < n; j++)
                    {
                        x[j] = x0[j] + value[j] - value[n + j];
                    }
                    return true;
                }

                // the leaving row: the smallest ratio, ties to the smallest basic variable (Bland)
                size_t leaving = m;
                double best = 0.0;
                for (size_t i = 0; i < m; i++)
                {
                    if (t[i][entering] > epsilon)
                    {
                        const double ratio = t[i][columns] / t[i][entering];
                        if (leaving == m || ratio < best - epsilon || (std::fabs(ratio - best) <= epsilon && basis[i] < basis[leaving]))
                        {
                            leaving = i;
                            best = ratio;
                        }
                    }
                }
                if (leaving == m)
                {
                    return false; // unbounded
                }

                const double scale = t[leaving][entering];
                for (double& value : t[leaving])
                {
                    value /= scale;
                }
                for (size_t i = 0; i <= m; i++)
                {
                    if (i == leaving)
                    {
                        continue;
                    }
                    const double factor = t[i][entering];
                    if (factor != 0.0)
                    {
                        for (size_t j = 0; j <= columns; j++)
                        {
                            t[i][j] -= factor * t[leaving][j];
                        }
                    }
                }
                basis[leaving] = entering;
            }
            return false;
        }
    };
}
