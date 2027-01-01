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

        /** @brief The largest value of min_k sum_j x_j A[k][j] over the x >= 0 of sum 1: the value of a matrix game

        Tells whether some combination of points (the columns) lies on the positive side of every row at once. Solved in its
        dual (the other player), whose tableau has a row per column of A and starts at a feasible vertex: for a dozen points
        and some tens of rows it takes microseconds.
        @param A: the rows one after the other, of aColumnCount coefficients each, between -1 and 1
        @param x: the combination reached
        @param aTolerance: the search ends, with a value not above it, once the value is known to be at most this
        @return false when the pivots run out*/
        static bool maximizeMinimum(const std::vector<double>& A, size_t aColumnCount, double aTolerance, std::vector<double>& x, double& aValue, size_t aMaximumPivots = 500)
        {
            const size_t m = aColumnCount;                     // the constraints of the dual
            const size_t n = m == 0 ? 0 : A.size() / m;        // its variables
            x.assign(m, 0.0);
            aValue = 0.0;
            if (n == 0)
            {
                return false;
            }
            /* The coefficients are shifted by 2, all positive: maximize sum y_k subject to sum_k (A[k][j] + 2) y_k <= 1,
            y >= 0, whose optimum is 1 / (value + 2). The tableau is the condensed one: only the columns out of the basis.*/
            const double shift = 2.0;
            const size_t width = n + 1;
            std::vector<double> t((m + 1) * width, 0.0);
            for (size_t j = 0; j < m; j++)
            {
                for (size_t k = 0; k < n; k++)
                {
                    t[j * width + k] = A[k * m + j] + shift;
                }
                t[j * width + n] = 1.0;
            }
            for (size_t k = 0; k < n; k++)
            {
                t[m * width + k] = -1.0;
            }
            // the variables of the rows and of the columns: y_k is k, the slack of the constraint j is n + j
            std::vector<size_t> rows(m), columns(n);
            for (size_t j = 0; j < m; j++)
            {
                rows[j] = n + j;
            }
            for (size_t k = 0; k < n; k++)
            {
                columns[k] = k;
            }
            const double epsilon = 1e-13;
            for (size_t pivot = 0; pivot < aMaximumPivots; pivot++)
            {
                const double* const objective = &t[m * width];
                if (objective[n] > 0.0 && 1.0 / objective[n] - shift <= aTolerance)
                {
                    aValue = 1.0 / objective[n] - shift;   // an upper bound of the value already
                    return true;
                }
                // the steepest column first; the first one (Bland) when it lasts, which cannot cycle
                size_t entering = n;
                for (size_t k = 0; k < n; k++)
                {
                    if (objective[k] < -epsilon && (entering == n || (pivot < 100 ? objective[k] < objective[entering] : columns[k] < columns[entering])))
                    {
                        entering = k;
                    }
                }
                if (entering == n)
                {
                    const double total = objective[n];
                    if (!(total > 0.0))
                    {
                        return false;
                    }
                    for (size_t k = 0; k < n; k++)
                    {
                        if (columns[k] >= n)
                        {
                            x[columns[k] - n] = std::max(0.0, objective[k]) / total;
                        }
                    }
                    aValue = 1.0 / total - shift;
                    return true;
                }
                size_t leaving = m;
                double best = 0.0;
                for (size_t j = 0; j < m; j++)
                {
                    const double a = t[j * width + entering];
                    if (a > epsilon)
                    {
                        const double ratio = t[j * width + n] / a;
                        if (leaving == m || ratio < best || (ratio == best && rows[j] < rows[leaving]))
                        {
                            leaving = j;
                            best = ratio;
                        }
                    }
                }
                if (leaving == m)
                {
                    return false;
                }
                double* const pivotRow = &t[leaving * width];
                const double inverse = 1.0 / pivotRow[entering];
                pivotRow[entering] = 1.0;
                for (size_t k = 0; k < width; k++)
                {
                    pivotRow[k] *= inverse;
                }
                for (size_t j = 0; j <= m; j++)
                {
                    if (j == leaving)
                    {
                        continue;
                    }
                    double* const row = &t[j * width];
                    const double factor = row[entering];
                    row[entering] = 0.0;
                    for (size_t k = 0; k < width; k++)
                    {
                        row[k] -= factor * pivotRow[k];
                    }
                }
                std::swap(rows[leaving], columns[entering]);
            }
            return false;
        }
    };
}
