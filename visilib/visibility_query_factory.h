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

#include "visilib_core.h"
#include "visilib.h"
#include "visibility_exact_query.h"

namespace visilib
{
    /** @brief The query of the arithmetic S, its lines of the family of the light the configuration asks for:
    - a directional light: rays all parallel, from the center of the light toward the origin, the light the receiver
      projected along them (see VisibilityExactQuery_::prepareDirectionalLight), the initial cell read on the screen of
      that family rather than on the pairs of vertices of the general space (MathPluckerParallel6);
    - a point light: the rays from the point (the light given as its point, see runExactQuery), the initial cell the
      shadow of the receiver on the screen of directions from it (MathPluckerPerspective6);
    - an area light: every line through the two sources, the general space (MathPlucker6).
    In the compiled library, each arithmetic is instantiated by its own file (src/query_*.cpp).*/
    template<class S>
    VisibilityExactQuery* createExactQueryOfArithmetic(GeometryOccluderSet* scene, const VisibilityExactQueryConfiguration& configuration, VisibilityQueryResult& result)
    {
        const S tolerance = getComputationTolerance<S>(configuration);
        switch (configuration.getLightType())
        {
        case VisibilityLightType::DIRECTIONAL:
            return new VisibilityExactQuery_<MathPluckerParallel6<S>, S>(scene, configuration, tolerance, result);
        case VisibilityLightType::POINT:
            return new VisibilityExactQuery_<MathPluckerPerspective6<S>, S>(scene, configuration, tolerance, result);
        default:
            return new VisibilityExactQuery_<MathPlucker6<S>, S>(scene, configuration, tolerance, result);
        }
    }

#ifdef VISILIB_COMPILED
    /* Explicit instantiation of the query of the arithmetic S: extern here, so that no other file compiles the solver, and
    defined in src/query_*.cpp. */
#define VISILIB_QUERY_OF_ARITHMETIC(S) \
        template VisibilityExactQuery* createExactQueryOfArithmetic<S>(GeometryOccluderSet*, const VisibilityExactQueryConfiguration&, VisibilityQueryResult&)

#ifndef VISILIB_NO_FLOAT
    extern VISILIB_QUERY_OF_ARITHMETIC(float);
#endif
#ifndef VISILIB_NO_DOUBLE
    extern VISILIB_QUERY_OF_ARITHMETIC(double);
#endif
#if defined(ENABLE_LEDA) && !defined(VISILIB_NO_LEDA_REAL)
    extern VISILIB_QUERY_OF_ARITHMETIC(MathLedaReal);
#endif
#if defined(ENABLE_GMP) && !defined(VISILIB_NO_GMP_FLOAT)
    extern VISILIB_QUERY_OF_ARITHMETIC(MathGmpFloat);
#endif
#if defined(ENABLE_GMP) && !defined(VISILIB_NO_GMP_RATIONAL)
    extern VISILIB_QUERY_OF_ARITHMETIC(MathGmpRational);
#endif
#if defined(ENABLE_MPFR) && !defined(VISILIB_NO_MPFR)
    extern VISILIB_QUERY_OF_ARITHMETIC(MathMpfr);
#endif
#if defined(ENABLE_GMP) && !defined(VISILIB_NO_LAZY_RATIONAL)
    extern VISILIB_QUERY_OF_ARITHMETIC(MathLazyRational);
#endif
#if defined(ENABLE_GMP) && !defined(VISILIB_NO_LAZY_GMP_FLOAT)
    extern VISILIB_QUERY_OF_ARITHMETIC(MathLazyGmpFloat);
#endif
#if defined(ENABLE_MPFR) && !defined(VISILIB_NO_LAZY_MPFR)
    extern VISILIB_QUERY_OF_ARITHMETIC(MathLazyMpfr);
#endif
#endif
}
