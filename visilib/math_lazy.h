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

#if defined(ENABLE_GMP)

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <memory>

#include <gmp.h>
#ifdef ENABLE_MPFI
#include <mpfi.h>
#endif

#include "math_gmp_rational.h"
#include "math_gmp_float.h"
#ifdef ENABLE_MPFR
#include "math_mpfr.h"
#endif

/* A lazy number: the value of an expression, known by intervals that enclose it, and computed in the underlying
arithmetic (the Value of the Traits) only when the intervals cannot decide a comparison.

In GMP rational, the exact coordinates of the deep vertices of the CSG grow to thousands of bits; in GMP float and
MPFR, every operation costs about 665 bits. Most decisions are signs far from zero, which an interval tells without
that value:
- every value keeps the expression it comes from (a node of a DAG: an operation and its operands) and a double
  interval, computed with it: the bounds in round to nearest, widened by one ulp each (round to nearest errs by at most
  half an ulp), so that the interval always contains the real value of the expression;
- a comparison the double intervals cannot decide asks the MPFI intervals (cIntervalPrecision bits), computed on
  demand from those of the operands and kept: a node holds one only once a comparison asked for it. The double
  intervals of the two nodes are then narrowed to their MPFI ones, so that the nodes built from them later start from
  tight double intervals (a value out of a cancellation, wider in double than itself, would otherwise make every
  expression built on it undecidable in double: a division by it is unbounded). Without MPFI
  (ENABLE_MPFI undefined), this stage is left out and the values of the arithmetic decide; the answers are the same, the
  comparisons close to a tie cost more (an evaluation of their expression);
- a comparison those cannot decide either (an exact zero, or a difference beyond their precision) asks the values of
  the arithmetic, computed on demand and kept: the same operations, in the same order, as the eager arithmetic would
  have done. A node whose value is known drops its operands: the DAG is pruned.

For an exact arithmetic (Traits::cIsExact: GMP rational), the value of a node is its real value: the intervals of a
pruned node are tightened around it, and the answers are those of the eager arithmetic, only the cost differs.

For a floating-point arithmetic (GMP float, MPFR), the value replayed at the default precision is bit for bit the value
the eager arithmetic computes, but it is not the real value: the intervals of a pruned node keep enclosing the real
value (they are not tightened around the float). A comparison decided by an interval gives the sign of the real value,
the eager one that of its rounded value; they differ only when the rounding error of the float (about 2^-665 relative)
is larger than the distance of the value to the threshold while the double interval (wider than that rounding error by
about 2^600) still excludes the threshold. That does not happen in practice, but it is not a theorem.

The square root exists only for the floating-point arithmetics (the exact ones take none, see
MathGeometry::toRealLine). */

/* The decisions taken at each stage, for the statistics of a query (see MathLazy::getStatistics): one count per
thread, shared by all the lazy arithmetics.*/
struct MathLazyStatistics
{
    size_t doubleDecisions = 0;     /**< @brief Comparisons decided by the double intervals*/
    size_t intervalDecisions = 0;   /**< @brief Comparisons decided by the MPFI intervals (none without MPFI)*/
    size_t exactDecisions = 0;      /**< @brief Comparisons decided by the values of the arithmetic*/
    size_t exactEvaluations = 0;    /**< @brief Nodes whose value in the arithmetic has been computed*/
};

typedef MathLazyStatistics MathLazyRationalStatistics;

inline MathLazyStatistics& getMathLazyStatistics()
{
    // per thread: queries may run in several threads at once (the scene bake), each reading its own counts
    static thread_local MathLazyStatistics statistics;
    return statistics;
}

/* The GMP rationals: exact, no square root.*/
struct MathLazyRationalTraits
{
    typedef MathGmpRational Value;
    static constexpr bool cIsExact = true;
    static constexpr bool cHasSqrt = false;

    static void neg(Value& r, const Value& a) { mpq_neg(r.v, a.v); }
    static void add(Value& r, const Value& a, const Value& b) { mpq_add(r.v, a.v, b.v); }
    static void sub(Value& r, const Value& a, const Value& b) { mpq_sub(r.v, a.v, b.v); }
    static void mul(Value& r, const Value& a, const Value& b) { mpq_mul(r.v, a.v, b.v); }
    static void div(Value& r, const Value& a, const Value& b) { mpq_div(r.v, a.v, b.v); }
    static int cmp(const Value& a, const Value& b) { return mpq_cmp(a.v, b.v); }

    /** @brief Truncates, with an error below one ulp; an infinity beyond the double range.*/
    static double toDouble(const Value& q) { return mpq_get_d(q.v); }

    static bool isExactlyDouble(const Value& q, double d)
    {
        if (mpz_cmp_ui(mpq_denref(q.v), 1) != 0 && (mpz_scan1(mpq_denref(q.v), 0) + 1 != mpz_sizeinbase(mpq_denref(q.v), 2)))
        {
            return false; // a denominator that is not a power of two
        }
        mpq_t t;
        mpq_init(t);
        mpq_set_d(t, d);
        const bool equal = mpq_equal(t, q.v) != 0;
        mpq_clear(t);
        return equal;
    }

#ifdef ENABLE_MPFI
    static void setInterval(mpfi_ptr anInterval, const Value& q) { mpfi_set_q(anInterval, q.v); }
#endif
};

/* The GMP floats, at the default precision when the value is computed (see configureArithmeticPrecision).*/
struct MathLazyGmpFloatTraits
{
    typedef MathGmpFloat Value;
    static constexpr bool cIsExact = false;
    static constexpr bool cHasSqrt = true;

    static void neg(Value& r, const Value& a) { mpf_neg(r.v, a.v); }
    static void add(Value& r, const Value& a, const Value& b) { mpf_add(r.v, a.v, b.v); }
    static void sub(Value& r, const Value& a, const Value& b) { mpf_sub(r.v, a.v, b.v); }
    static void mul(Value& r, const Value& a, const Value& b) { mpf_mul(r.v, a.v, b.v); }
    static void div(Value& r, const Value& a, const Value& b) { mpf_div(r.v, a.v, b.v); }
    static void sqrt(Value& r, const Value& a) { mpf_sqrt(r.v, a.v); }
    static int cmp(const Value& a, const Value& b) { return mpf_cmp(a.v, b.v); }

    /** @brief Truncates, with an error below one ulp.*/
    static double toDouble(const Value& f) { return mpf_get_d(f.v); }

    static bool isExactlyDouble(const Value& f, double d) { return mpf_cmp_d(f.v, d) == 0; }

#ifdef ENABLE_MPFI
    static void setInterval(mpfi_ptr anInterval, const Value& f)
    {
        // every limb the float holds, so that the conversion to MPFR is exact
        const mpfr_prec_t precision = std::max<mpfr_prec_t>(MPFR_PREC_MIN, mpfr_prec_t(std::abs(f.v[0]._mp_size)) * GMP_NUMB_BITS);
        mpfr_t t;
        mpfr_init2(t, precision);
        mpfr_set_f(t, f.v, MPFR_RNDN);
        mpfi_set_fr(anInterval, t);
        mpfr_clear(t);
    }
#endif
};

#ifdef ENABLE_MPFR
/* The MPFR floats, rounded to nearest, at the default precision when the value is computed.*/
struct MathLazyMpfrTraits
{
    typedef MathMpfr Value;
    static constexpr bool cIsExact = false;
    static constexpr bool cHasSqrt = true;

    static void neg(Value& r, const Value& a) { mpfr_neg(r.v, a.v, MPFR_RNDN); }
    static void add(Value& r, const Value& a, const Value& b) { mpfr_add(r.v, a.v, b.v, MPFR_RNDN); }
    static void sub(Value& r, const Value& a, const Value& b) { mpfr_sub(r.v, a.v, b.v, MPFR_RNDN); }
    static void mul(Value& r, const Value& a, const Value& b) { mpfr_mul(r.v, a.v, b.v, MPFR_RNDN); }
    static void div(Value& r, const Value& a, const Value& b) { mpfr_div(r.v, a.v, b.v, MPFR_RNDN); }
    static void sqrt(Value& r, const Value& a) { mpfr_sqrt(r.v, a.v, MPFR_RNDN); }
    static int cmp(const Value& a, const Value& b) { return mpfr_cmp(a.v, b.v); }

    /** @brief Rounds to nearest, with an error of half an ulp.*/
    static double toDouble(const Value& f) { return mpfr_get_d(f.v, MPFR_RNDN); }

    static bool isExactlyDouble(const Value& f, double d) { return mpfr_cmp_d(f.v, d) == 0; }

#ifdef ENABLE_MPFI
    static void setInterval(mpfi_ptr anInterval, const Value& f) { mpfi_set_fr(anInterval, f.v); }
#endif
};
#endif

template<class Traits>
struct MathLazy
{
    typedef typename Traits::Value Value;

#ifdef ENABLE_MPFI
    /** @brief The precision, in bits, of the MPFI intervals.*/
    static constexpr mpfr_prec_t cIntervalPrecision = 256;
#endif
    /** @brief The relative width below which the middle of the double interval is taken as the value (see to_double).*/
    static constexpr double cNarrowWidth = 1e-12;

    MathLazy() : mNode(zero())
    {
    }

    MathLazy(double d) : mNode(fromDouble(d))
    {
    }

    MathLazy(int i) : mNode(fromDouble(double(i)))
    {
    }

    MathLazy(const Value& v) : mNode(fromValue(v))
    {
    }

    MathLazy operator-() const
    {
        return MathLazy(makeNode(NEG, mNode, nullptr));
    }

    MathLazy& operator+=(const MathLazy& rhs) { mNode = makeNode(ADD, mNode, rhs.mNode); return *this; }
    MathLazy& operator-=(const MathLazy& rhs) { mNode = makeNode(SUB, mNode, rhs.mNode); return *this; }
    MathLazy& operator*=(const MathLazy& rhs) { mNode = makeNode(MUL, mNode, rhs.mNode); return *this; }
    MathLazy& operator/=(const MathLazy& rhs) { mNode = makeNode(DIV, mNode, rhs.mNode); return *this; }

    friend MathLazy operator+(const MathLazy& a, const MathLazy& b) { return MathLazy(makeNode(ADD, a.mNode, b.mNode)); }
    friend MathLazy operator-(const MathLazy& a, const MathLazy& b) { return MathLazy(makeNode(SUB, a.mNode, b.mNode)); }
    friend MathLazy operator*(const MathLazy& a, const MathLazy& b) { return MathLazy(makeNode(MUL, a.mNode, b.mNode)); }
    friend MathLazy operator/(const MathLazy& a, const MathLazy& b) { return MathLazy(makeNode(DIV, a.mNode, b.mNode)); }

    friend bool operator<(const MathLazy& a, const MathLazy& b) { return compare(a, b) < 0; }
    friend bool operator>(const MathLazy& a, const MathLazy& b) { return compare(a, b) > 0; }
    friend bool operator<=(const MathLazy& a, const MathLazy& b) { return compare(a, b) <= 0; }
    friend bool operator>=(const MathLazy& a, const MathLazy& b) { return compare(a, b) >= 0; }
    friend bool operator==(const MathLazy& a, const MathLazy& b) { return compare(a, b) == 0; }
    friend bool operator!=(const MathLazy& a, const MathLazy& b) { return compare(a, b) != 0; }

    /** @brief -1, 0 or +1 as a is below, equal to or above b: by the double intervals, then the MPFI intervals (when
    built with MPFI), then the values of the arithmetic.*/
    static int compare(const MathLazy& a, const MathLazy& b)
    {
        const Node& x = *a.mNode;
        const Node& y = *b.mNode;
        if (x.hi < y.lo)
        {
            getStatistics().doubleDecisions++;
            return -1;
        }
        if (x.lo > y.hi)
        {
            getStatistics().doubleDecisions++;
            return 1;
        }
        if (x.lo == x.hi && y.lo == y.hi && x.lo == y.lo)
        {
            // two intervals of width zero: each value is that double exactly (only a leaf, or its negation, has one;
            // a float leaf then holds that double too)
            getStatistics().doubleDecisions++;
            return 0;
        }
#ifdef ENABLE_MPFI
        const int interval = mpfi_cmp(intervalOf(a.mNode), intervalOf(b.mNode));
        narrowToInterval(*a.mNode, intervalOf(a.mNode));
        narrowToInterval(*b.mNode, intervalOf(b.mNode));
        if (interval != 0 && !mpfi_nan_p(intervalOf(a.mNode)) && !mpfi_nan_p(intervalOf(b.mNode)))
        {
            getStatistics().intervalDecisions++;
            return interval < 0 ? -1 : 1;
        }
#endif
        getStatistics().exactDecisions++;
        const int exact = Traits::cmp(exactOf(a.mNode), exactOf(b.mNode));
        return exact < 0 ? -1 : (exact > 0 ? 1 : 0);
    }

    /** @brief The sign of the value: -1, 0 or +1.*/
    int sign() const
    {
        return compare(*this, MathLazy());
    }

    MathLazy abs() const
    {
        return sign() < 0 ? -*this : *this;
    }

    /** @brief The square root (only for the floating-point arithmetics: the Traits of a rational have none).*/
    MathLazy sqrt() const
    {
        static_assert(Traits::cHasSqrt, "the exact arithmetics take no square root");
        return MathLazy(makeNode(SQRT, mNode, nullptr));
    }

    /** @brief The value in the arithmetic: the exact value for a rational, the value the eager arithmetic computes for a
    float.*/
    Value exact() const
    {
        return exactOf(mNode);
    }

    /** @brief A double close to the value: the value of the arithmetic rounded when it is known, otherwise the middle
    of the double interval when it is narrow (cNarrowWidth relative), or the middle of the MPFI interval, or the value of
    the arithmetic rounded when the MPFI interval is unbounded. The middle of a wide double interval says little: that
    of [-w, w] is 0, whatever the value.*/
    double to_double() const
    {
        const Node& n = *mNode;
        if (n.exact)
        {
            return Traits::toDouble(*n.exact);
        }
        if (std::isfinite(n.lo) && std::isfinite(n.hi) && n.hi - n.lo <= cNarrowWidth * std::max(std::fabs(n.lo), std::fabs(n.hi)))
        {
            return n.lo == n.hi ? n.lo : 0.5 * n.lo + 0.5 * n.hi;
        }
#ifdef ENABLE_MPFI
        mpfr_t middle;
        mpfr_init2(middle, cIntervalPrecision);
        mpfi_mid(middle, intervalOf(mNode));
        const double result = mpfr_get_d(middle, MPFR_RNDN);
        mpfr_clear(middle);
        if (std::isfinite(result))
        {
            return result;
        }
#endif
        return Traits::toDouble(exactOf(mNode));
    }

    bool isfinite() const
    {
        return true;
    }

    /** @brief The double interval of the value, for the tests.*/
    double lower() const { return mNode->lo; }
    double upper() const { return mNode->hi; }

    /** @brief Whether the value of the arithmetic is known (computed, or the value of a leaf), for the tests.*/
    bool hasExact() const { return mNode->exact != nullptr; }

    /** @brief Whether the expression of the value still holds operands (it is pruned once its value is known).*/
    bool hasOperands() const { return mNode->a != nullptr; }

#ifdef ENABLE_MPFI
    /** @brief The MPFI interval of the value, for the tests.*/
    void getInterval(mpfi_t anInterval) const
    {
        mpfi_set(anInterval, intervalOf(mNode));
    }

    /** @brief Whether the node of the value holds its MPFI interval (it is allocated once a comparison asks for it), for the tests.*/
    bool hasInterval() const { return mNode->interval != nullptr; }
#endif

    static MathLazyStatistics& getStatistics()
    {
        return getMathLazyStatistics();
    }

private:
    enum Operation : unsigned char
    {
        LEAF,
        ADD,
        SUB,
        MUL,
        DIV,
        NEG,
        SQRT
    };

#ifdef ENABLE_MPFI
    /** @brief An MPFI interval of cIntervalPrecision bits, allocated with the node that asks for it.*/
    struct Interval
    {
        mpfi_t v;
        Interval() { mpfi_init2(v, cIntervalPrecision); }
        ~Interval() { mpfi_clear(v); }
        Interval(const Interval&) = delete;
        Interval& operator=(const Interval&) = delete;
    };
#endif

    /* A node of the expression. Most of them are decided by their double interval alone: the MPFI interval and the
    value of the arithmetic are allocated only when a comparison asks for them.*/
    struct Node
    {
        Operation operation = LEAF;
        double lo = 0.0;
        double hi = 0.0;
        std::shared_ptr<Node> a;
        std::shared_ptr<Node> b;
#ifdef ENABLE_MPFI
        std::unique_ptr<Interval> interval;
#endif
        std::unique_ptr<Value> exact;
    };

    explicit MathLazy(const std::shared_ptr<Node>& aNode) : mNode(aNode)
    {
    }

    static double down(double x)
    {
        return std::nextafter(x, -std::numeric_limits<double>::infinity());
    }

    static double up(double x)
    {
        return std::nextafter(x, std::numeric_limits<double>::infinity());
    }

    static void setUnbounded(Node& n)
    {
        n.lo = -std::numeric_limits<double>::infinity();
        n.hi = std::numeric_limits<double>::infinity();
    }

    /** @brief The interval around a value that is the real value of its node: Traits::toDouble errs by less than one
    ulp, and returns an infinity beyond the double range.*/
    static void setAround(Node& n, const Value& v)
    {
        const double d = Traits::toDouble(v);
        if (!std::isfinite(d))
        {
            setUnbounded(n);
            return;
        }
        if (Traits::isExactlyDouble(v, d))
        {
            n.lo = n.hi = d;
        }
        else
        {
            n.lo = down(d);
            n.hi = up(d);
        }
    }

    /** @brief The node of the default value. One per thread: a comparison writes the intervals of its nodes with no
    lock, and queries may run in several threads at once (the scene bake).*/
    static const std::shared_ptr<Node>& zero()
    {
        static thread_local const std::shared_ptr<Node> node = fromDouble(0.0);
        return node;
    }

    static std::shared_ptr<Node> fromDouble(double d)
    {
        std::shared_ptr<Node> n = std::make_shared<Node>();
        if (std::isfinite(d))
        {
            n->lo = n->hi = d;
        }
        else
        {
            setUnbounded(*n);
        }
        n->exact.reset(new Value(d));
        return n;
    }

    /** @brief A leaf: the value is its real value.*/
    static std::shared_ptr<Node> fromValue(const Value& v)
    {
        std::shared_ptr<Node> n = std::make_shared<Node>();
        n->exact.reset(new Value(v));
        setAround(*n, v);
        return n;
    }

#ifdef ENABLE_MPFI
    /** @brief Narrow the double interval of the node to anInterval, its MPFI interval, rounded outward: both enclose
    the real value, so does their intersection.*/
    static void narrowToInterval(Node& n, mpfi_srcptr anInterval)
    {
        if (mpfi_nan_p(anInterval))
        {
            return;
        }
        mpfr_t bound;
        mpfr_init2(bound, cIntervalPrecision);
        mpfi_get_left(bound, anInterval);
        const double lo = mpfr_get_d(bound, MPFR_RNDD);
        mpfi_get_right(bound, anInterval);
        const double hi = mpfr_get_d(bound, MPFR_RNDU);
        mpfr_clear(bound);
        n.lo = std::max(n.lo, lo);
        n.hi = std::min(n.hi, hi);
    }
#endif

    /** @brief A node of the expression, with its double interval.*/
    static std::shared_ptr<Node> makeNode(Operation anOperation, const std::shared_ptr<Node>& a, const std::shared_ptr<Node>& b)
    {
        std::shared_ptr<Node> n = std::make_shared<Node>();
        n->operation = anOperation;
        n->a = a;
        n->b = b;

        const double alo = a->lo, ahi = a->hi;
        double lo = 0.0, hi = 0.0;
        switch (anOperation)
        {
        case NEG:
            lo = -ahi;
            hi = -alo;
            break;
        case ADD:
            lo = down(alo + b->lo);
            hi = up(ahi + b->hi);
            break;
        case SUB:
            lo = down(alo - b->hi);
            hi = up(ahi - b->lo);
            break;
        case MUL:
        {
            const double p1 = alo * b->lo, p2 = alo * b->hi, p3 = ahi * b->lo, p4 = ahi * b->hi;
            lo = down(std::min(std::min(p1, p2), std::min(p3, p4)));
            hi = up(std::max(std::max(p1, p2), std::max(p3, p4)));
            break;
        }
        case DIV:
        {
            if (b->lo <= 0.0 && b->hi >= 0.0)
            {
                setUnbounded(*n);
                return n;
            }
            const double q1 = alo / b->lo, q2 = alo / b->hi, q3 = ahi / b->lo, q4 = ahi / b->hi;
            lo = down(std::min(std::min(q1, q2), std::min(q3, q4)));
            hi = up(std::max(std::max(q1, q2), std::max(q3, q4)));
            break;
        }
        case SQRT:
        {
            // std::sqrt rounds correctly; a negative part of the operand has no root and is left out
            if (ahi < 0.0)
            {
                setUnbounded(*n);
                return n;
            }
            lo = alo > 0.0 ? down(std::sqrt(alo)) : 0.0;
            hi = up(std::sqrt(ahi));
            break;
        }
        default:
            break;
        }
        // an infinity times zero, or an overflow: the interval says nothing, the next stage decides
        if (std::isnan(lo) || std::isnan(hi))
        {
            setUnbounded(*n);
        }
        else
        {
            n->lo = lo;
            n->hi = hi;
        }
        return n;
    }

#ifdef ENABLE_MPFI
    /** @brief The MPFI interval of the node, computed with those of its operands and kept.*/
    static mpfi_srcptr intervalOf(const std::shared_ptr<Node>& aNode)
    {
        Node& n = *aNode;
        if (n.interval)
        {
            return n.interval->v;
        }
        std::unique_ptr<Interval> interval(new Interval());
        if (n.exact && (Traits::cIsExact || n.operation == LEAF))
        {
            // the real value of the node
            Traits::setInterval(interval->v, *n.exact);
        }
        else if (!n.a)
        {
            // a float node pruned before it had an MPFI interval: its value is not the real one, its double interval
            // still encloses the real one
            mpfi_interv_d(interval->v, n.lo, n.hi);
        }
        else
        {
            switch (n.operation)
            {
            case NEG: mpfi_neg(interval->v, intervalOf(n.a)); break;
            case ADD: mpfi_add(interval->v, intervalOf(n.a), intervalOf(n.b)); break;
            case SUB: mpfi_sub(interval->v, intervalOf(n.a), intervalOf(n.b)); break;
            case MUL: mpfi_mul(interval->v, intervalOf(n.a), intervalOf(n.b)); break;
            case DIV: mpfi_div(interval->v, intervalOf(n.a), intervalOf(n.b)); break;
            case SQRT: mpfi_sqrt(interval->v, intervalOf(n.a)); break;
            default: break;
            }
        }
        n.interval = std::move(interval);
        return n.interval->v;
    }
#endif

    /** @brief The value of the node in the arithmetic, computed with those of its operands and kept: the operands are
    then dropped. For an exact arithmetic, the intervals are tightened around it.*/
    static const Value& exactOf(const std::shared_ptr<Node>& aNode)
    {
        Node& n = *aNode;
        if (n.exact)
        {
            return *n.exact;
        }
        // a new value at the default precision, as the eager arithmetic makes for the result of each operation
        std::unique_ptr<Value> value(new Value());
        switch (n.operation)
        {
        case NEG: Traits::neg(*value, exactOf(n.a)); break;
        case ADD: Traits::add(*value, exactOf(n.a), exactOf(n.b)); break;
        case SUB: Traits::sub(*value, exactOf(n.a), exactOf(n.b)); break;
        case MUL: Traits::mul(*value, exactOf(n.a), exactOf(n.b)); break;
        case DIV: Traits::div(*value, exactOf(n.a), exactOf(n.b)); break;
        case SQRT:
            if constexpr (Traits::cHasSqrt)
            {
                Traits::sqrt(*value, exactOf(n.a));
            }
            break;
        default: break;
        }
        n.exact = std::move(value);
        getStatistics().exactEvaluations++;

        n.a.reset();
        n.b.reset();
        if constexpr (Traits::cIsExact)
        {
            setAround(n, *n.exact);
#ifdef ENABLE_MPFI
            if (n.interval)
            {
                Traits::setInterval(n.interval->v, *n.exact);
            }
#endif
        }
        return *n.exact;
    }

    std::shared_ptr<Node> mNode;
};

template<class Traits>
inline std::ostream& operator<<(std::ostream& stream, const MathLazy<Traits>& val)
{
    return stream << val.to_double();
}

/** @brief The lazy exact rational: the values of MathGmpRational, decided by intervals first.*/
typedef MathLazy<MathLazyRationalTraits> MathLazyRational;

/** @brief The lazy GMP float: the values of MathGmpFloat, decided by intervals first.*/
typedef MathLazy<MathLazyGmpFloatTraits> MathLazyGmpFloat;

#ifdef ENABLE_MPFR
/** @brief The lazy MPFR float: the values of MathMpfr, decided by intervals first.*/
typedef MathLazy<MathLazyMpfrTraits> MathLazyMpfr;
#endif

#endif
