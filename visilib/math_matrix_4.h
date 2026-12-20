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

#include <string.h> //for memset
#include <math.h>
#include <cmath>
#include <ostream>

#include "math_vector_3.h"
#include "math_plane_3.h"

namespace visilib
{
    template<class S>
    class MathMatrix4_;
    typedef MathMatrix4_<float> MathMatrix4f;
    typedef MathMatrix4_<double> MathMatrix4d;

    /** @brief Represents a 4x4 transformation matrix in 3D space, column major as OpenGL keeps them: element i of
       data() is row i % 4, column i / 4.
       @param S the coordinates representation (float, double, exact)
    */
    template<class S>
    class MathMatrix4_
    {
    public:
        /** @brief The zero matrix. */
        MathMatrix4_()
        {
            memset(&f[0], 0, 16 * sizeof(S));
        }

        /** @brief The matrix of 16 values, column major. */
        explicit MathMatrix4_(const S someValues[16])
        {
            for (int i = 0; i < 16; i++)
            {
                f[i] = someValues[i];
            }
        }

        /** @brief The identity matrix. */
        static MathMatrix4_ identity()
        {
            MathMatrix4_ m;
            m.setIdentity();
            return m;
        }

        /** @brief Set to the identity matrix. */
        void setIdentity()
        {
            for (int i = 0; i < 16; i++)
            {
                f[i] = (i % 5 == 0) ? S(1) : S(0);
            }
        }

        /** @brief The 16 values, column major (for glLoadMatrix, glGetDoublev, gluUnProject). */
        S* data() { return &f[0]; }
        const S* data() const { return &f[0]; }

        /** @brief Element i of the column-major values: row i % 4, column i / 4. */
        S& operator[](int i) { return f[i]; }
        S operator[](int i) const { return f[i]; }

        /** @brief The element of row aRow and column aColumn. */
        S& at(int aRow, int aColumn) { return v[aColumn][aRow]; }
        S at(int aRow, int aColumn) const { return v[aColumn][aRow]; }

        /** @brief The row aRow, its four elements. */
        void getRow(int aRow, S anOut[4]) const
        {
            for (int c = 0; c < 4; c++)
            {
                anOut[c] = v[c][aRow];
            }
        }

        /** @brief aLeft x aRight. */
        static MathMatrix4_ multiply(const MathMatrix4_& aLeft, const MathMatrix4_& aRight)
        {
            MathMatrix4_ result;
            for (int c = 0; c < 4; c++)
            {
                for (int r = 0; r < 4; r++)
                {
                    S sum = S(0);
                    for (int k = 0; k < 4; k++)
                    {
                        sum += aLeft.f[k * 4 + r] * aRight.f[c * 4 + k];
                    }
                    result.f[c * 4 + r] = sum;
                }
            }
            return result;
        }

        MathMatrix4_ operator*(const MathMatrix4_& aRight) const
        {
            return multiply(*this, aRight);
        }

        /** @brief This matrix x aPoint, the point homogeneous (w = 1 for a point, 0 for a direction); anOut may be aPoint. */
        void transform(const S aPoint[4], S anOut[4]) const
        {
            S result[4];
            for (int r = 0; r < 4; r++)
            {
                result[r] = f[r] * aPoint[0] + f[4 + r] * aPoint[1] + f[8 + r] * aPoint[2] + f[12 + r] * aPoint[3];
            }
            for (int r = 0; r < 4; r++)
            {
                anOut[r] = result[r];
            }
        }

        /** @brief The inverse by cofactors; false (anOut untouched) when the matrix is singular. anOut may be this matrix. */
        bool invert(MathMatrix4_& anOut) const
        {
            const S* m = f;
            S inv[16];
            inv[0] = m[5] * m[10] * m[15] - m[5] * m[11] * m[14] - m[9] * m[6] * m[15] + m[9] * m[7] * m[14] + m[13] * m[6] * m[11] - m[13] * m[7] * m[10];
            inv[4] = -m[4] * m[10] * m[15] + m[4] * m[11] * m[14] + m[8] * m[6] * m[15] - m[8] * m[7] * m[14] - m[12] * m[6] * m[11] + m[12] * m[7] * m[10];
            inv[8] = m[4] * m[9] * m[15] - m[4] * m[11] * m[13] - m[8] * m[5] * m[15] + m[8] * m[7] * m[13] + m[12] * m[5] * m[11] - m[12] * m[7] * m[9];
            inv[12] = -m[4] * m[9] * m[14] + m[4] * m[10] * m[13] + m[8] * m[5] * m[14] - m[8] * m[6] * m[13] - m[12] * m[5] * m[10] + m[12] * m[6] * m[9];
            inv[1] = -m[1] * m[10] * m[15] + m[1] * m[11] * m[14] + m[9] * m[2] * m[15] - m[9] * m[3] * m[14] - m[13] * m[2] * m[11] + m[13] * m[3] * m[10];
            inv[5] = m[0] * m[10] * m[15] - m[0] * m[11] * m[14] - m[8] * m[2] * m[15] + m[8] * m[3] * m[14] + m[12] * m[2] * m[11] - m[12] * m[3] * m[10];
            inv[9] = -m[0] * m[9] * m[15] + m[0] * m[11] * m[13] + m[8] * m[1] * m[15] - m[8] * m[3] * m[13] - m[12] * m[1] * m[11] + m[12] * m[3] * m[9];
            inv[13] = m[0] * m[9] * m[14] - m[0] * m[10] * m[13] - m[8] * m[1] * m[14] + m[8] * m[2] * m[13] + m[12] * m[1] * m[10] - m[12] * m[2] * m[9];
            inv[2] = m[1] * m[6] * m[15] - m[1] * m[7] * m[14] - m[5] * m[2] * m[15] + m[5] * m[3] * m[14] + m[13] * m[2] * m[7] - m[13] * m[3] * m[6];
            inv[6] = -m[0] * m[6] * m[15] + m[0] * m[7] * m[14] + m[4] * m[2] * m[15] - m[4] * m[3] * m[14] - m[12] * m[2] * m[7] + m[12] * m[3] * m[6];
            inv[10] = m[0] * m[5] * m[15] - m[0] * m[7] * m[13] - m[4] * m[1] * m[15] + m[4] * m[3] * m[13] + m[12] * m[1] * m[7] - m[12] * m[3] * m[5];
            inv[14] = -m[0] * m[5] * m[14] + m[0] * m[6] * m[13] + m[4] * m[1] * m[14] - m[4] * m[2] * m[13] - m[12] * m[1] * m[6] + m[12] * m[2] * m[5];
            inv[3] = -m[1] * m[6] * m[11] + m[1] * m[7] * m[10] + m[5] * m[2] * m[11] - m[5] * m[3] * m[10] - m[9] * m[2] * m[7] + m[9] * m[3] * m[6];
            inv[7] = m[0] * m[6] * m[11] - m[0] * m[7] * m[10] - m[4] * m[2] * m[11] + m[4] * m[3] * m[10] + m[8] * m[2] * m[7] - m[8] * m[3] * m[6];
            inv[11] = -m[0] * m[5] * m[11] + m[0] * m[7] * m[9] + m[4] * m[1] * m[11] - m[4] * m[3] * m[9] - m[8] * m[1] * m[7] + m[8] * m[3] * m[5];
            inv[15] = m[0] * m[5] * m[10] - m[0] * m[6] * m[9] - m[4] * m[1] * m[10] + m[4] * m[2] * m[9] + m[8] * m[1] * m[6] - m[8] * m[2] * m[5];
            const S det = m[0] * inv[0] + m[1] * inv[4] + m[2] * inv[8] + m[3] * inv[12];
            if (det == S(0) || !std::isfinite(double(det)))
            {
                return false;
            }
            for (int i = 0; i < 16; i++)
            {
                anOut.f[i] = inv[i] / det;
            }
            return true;
        }

        MathVector3_<S>  multiply(const MathVector3_<S>& aVector) const
        {
            return MathVector3_<S>(
                v[0][0] * aVector.x + v[1][0] * aVector.y + v[2][0] * aVector.z + v[3][0],
                v[0][1] * aVector.x + v[1][1] * aVector.y + v[2][1] * aVector.z + v[3][1],
                v[0][2] * aVector.x + v[1][2] * aVector.y + v[2][2] * aVector.z + v[3][2]);
        }

        MathPlane3_<S> multiply(const MathPlane3_<S> & aVector) const
        {
            return MathPlane3_<S>(
                v[0][0] * aVector.mNormal.x + v[1][0] * aVector.mNormal.y + v[2][0] * aVector.mNormal.z + v[3][0] * aVector.d,
                v[0][1] * aVector.mNormal.x + v[1][1] * aVector.mNormal.y + v[2][1] * aVector.mNormal.z + v[3][1] * aVector.d,
                v[0][2] * aVector.mNormal.x + v[1][2] * aVector.mNormal.y + v[2][2] * aVector.mNormal.z + v[3][2] * aVector.d,
                v[0][3] * aVector.mNormal.x + v[1][3] * aVector.mNormal.y + v[2][3] * aVector.mNormal.z + v[3][3] * aVector.d);
        }

        void setRotateZ(S phi)
        {
            memset(&f[0], 0, 16 * sizeof(S));
            v[2][2] = 1; v[3][3] = 1;

            //rotate z
            v[0][0] = cos(phi);
            v[0][1] = sin(phi);

            v[1][0] = -sin(phi);
            v[1][1] = cos(phi);
        }

        void  setRotateY(S alpha)
        {
            memset(&f[0], 0, 16 * sizeof(S));
            v[1][1] = 1; v[3][3] = 1;

            //rotate y
            v[0][0] = cos(alpha);
            v[0][2] = -sin(alpha);
            v[2][0] = sin(alpha);
            v[2][2] = cos(alpha);
        }

        void  setRotateX(S theta)
        {
            memset(&f[0], 0, 16 * sizeof(S));
            v[0][0] = 1; v[3][3] = 1;

            //rotate x
            v[1][1] = cos(theta);
            v[1][2] = sin(theta);
            v[2][1] = -sin(theta);
            v[2][2] = cos(theta);
        }

        void setTranslation(const MathVector3_<S> & aCenter)
        {
            v[3][0] = aCenter.x;
            v[3][1] = aCenter.y;
            v[3][2] = aCenter.z;
        }

        void setOrthogonalBasisInverseTranspose(const MathVector3_<S> & uAxis, const MathVector3_<S> & vAxis, const MathVector3_<S> & wAxis)
        {
            v[0][0] = uAxis.x; v[0][1] = uAxis.y; v[0][2] = uAxis.z; 
            v[1][0] = vAxis.x; v[1][1] = vAxis.y; v[1][2] = vAxis.z; 
            v[2][0] = wAxis.x; v[2][1] = wAxis.y; v[2][2] = wAxis.z;  
            v[3][3] = 1;  
        }

        friend std::ostream& operator<<(std::ostream & os, const MathMatrix4_ & m)
        {
            os << "[" << m.v[0][0] << "," << m.v[1][0] << "," << m.v[2][0] <<  "," << m.v[3][0] << "]" << std::endl;
            os << "[" << m.v[0][1] << "," << m.v[1][1] << "," << m.v[2][1] <<  "," << m.v[3][1] << "]" << std::endl;
            os << "[" << m.v[0][2] << "," << m.v[1][2] << "," << m.v[2][2] <<  "," << m.v[3][2] << "]" << std::endl;
            os << "[" << m.v[0][3] << "," << m.v[1][3] << "," << m.v[2][3] <<  "," << m.v[3][3] << "]" << std::endl;
            return os;
        }
    private:
        union
        {
            S v[4][4];
            S f[16];
        };
    };
}
