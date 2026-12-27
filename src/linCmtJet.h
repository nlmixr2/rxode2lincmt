#ifndef __LINCMTJET_H__
#define __LINCMTJET_H__
// Forward-mode jets for the linCmt() kernel: the value and, in NM directions,
// the gradient (ORD 1, dualN) or the gradient and Hessian (ORD 2, jet2), all
// carried through ONE pass of the kernel.  stan's fvar carries one tangent, so
// p directions cost p passes (and a Hessian p(p+1)/2 nested ones), each
// repeating every exp(), division and branch.  The width NM is a template
// parameter (the driver takes the smallest that holds the requested
// directions; unused tail entries stay zero).  The VALUE of every operation
// is computed exactly as stan's fvar does, so a jet's value is bitwise the
// fvar value; the derivatives agree to round-off.
#include <cmath>
#include <limits>

// The widest a linCmt() model can request: 2*ncmt + oral0 with ncmt <= 3.
#define RX_LINCMT_DUAL_MAX 7

namespace stan {
  namespace math {

    template <int NM, int ORD>
    struct jet {
      static constexpr int NH = ORD > 1 ? NM * (NM + 1) / 2 : 0;
      double v_;
      // first-order jets pad the gradient to an even length so it runs in 2-wide vector pairs
      static constexpr int NP = ORD == 1 ? (NM + 1) / 2 * 2 : NM;
      double g_[NP];
      static constexpr int NHP = (NH + 1) / 2 * 2;  // padded to vector pairs
      double h_[NHP > 0 ? NHP : 1];  // packed upper triangle, row by row

      // Left uninitialised: the kernel's work arrays are written before they are read
      // (a zeroing constructor cost more than the arithmetic on the short lanes).
      struct Raw {};
      // a first-order jet's h_ is a dummy that copies read: set it, or gcc -O3 warns
      inline void dummy() { if constexpr (NHP == 0) h_[0] = 0.0; }
      inline jet() { dummy(); }
      inline jet(double v, Raw) : v_(v) { dummy(); }
      // Non-explicit on purpose: the kernels write `T x = 0.0;` and mix
      // doubles into T expressions throughout.
      inline jet(double v) : v_(v) { clear(); }
      inline void clear() {
        dummy();
        for (int i = 0; i < NP; ++i) g_[i] = 0.0;
        for (int i = 0; i < NHP; ++i) h_[i] = 0.0;
      }
      inline double val() const { return v_; }
      static inline jet seed(double v, int j) {
        jet r(v);
        r.g_[j] = 1.0;
        return r;
      }
      // index of (i, j) in the packed Hessian
      static inline int at(int i, int j) {
        if (i > j) { const int s = i; i = j; j = s; }
        return i * NM - i * (i - 1) / 2 + (j - i);
      }
    };
    template <int N> using dualN = jet<N, 1>;
    template <int NM> using jet2 = jet<NM, 2>;

    // 2-wide gradient lanes (GCC/clang vector extension: not every build
    // auto-vectorizes, as R compiles with -O2); the pointers alias the plain double arrays
    typedef double jv2 __attribute__((vector_size(16), may_alias, aligned(8)));
    template <typename P> inline jv2* jvp(P* g) { return reinterpret_cast<jv2*>(g); }
    template <typename P> inline const jv2* jvp(const P* g) { return reinterpret_cast<const jv2*>(g); }
    inline jv2 jsplat(double x) { return jv2{x, x}; }

    // the lanes are short: the loop control costs more than the arithmetic (the trip counts are
    // the template width: fully unrolled)
#define RX_JET_UNROLL _Pragma("GCC unroll 16")

    // r = f(a) from f, f', f'': g = f' a.g, h = f' a.h + f'' a.g a.g'
    template <int NM, int ORD>
    inline jet<NM, ORD> jetLift(const jet<NM, ORD>& a, double f, double f1, double f2) {
      jet<NM, ORD> r(f, typename jet<NM, ORD>::Raw());
      if constexpr (ORD == 1) {
        const jv2 s = jsplat(f1);
        RX_JET_UNROLL
        for (int k = 0; k < jet<NM, ORD>::NP / 2; ++k) jvp(r.g_)[k] = s * jvp(a.g_)[k];
        return r;
      } else {
        const jv2 s1 = jsplat(f1);
        RX_JET_UNROLL
        for (int k = 0; k < jet<NM, ORD>::NHP / 2; ++k) jvp(r.h_)[k] = s1 * jvp(a.h_)[k];
        int p = 0;
        RX_JET_UNROLL
        for (int i = 0; i < NM; ++i) {
          r.g_[i] = f1 * a.g_[i];
          const jv2 s2 = jsplat(f2 * a.g_[i]);
          int j = i;
          RX_JET_UNROLL
          for (; j + 1 < NM; j += 2, p += 2) jvp(r.h_ + p)[0] += s2 * jvp(a.g_ + j)[0];
          RX_JET_UNROLL
          for (; j < NM; ++j, ++p) r.h_[p] += f2 * a.g_[i] * a.g_[j];
        }
        return r;
      }
    }

// the lanes are short: a call per operator costs more than the arithmetic
#define RX_JET_AI inline __attribute__((always_inline))
#define RX_JET_T template <int NM, int ORD>
#define RX_JET jet<NM, ORD>
    RX_JET_T RX_JET_AI RX_JET operator+(const RX_JET& a, const RX_JET& b) {
      RX_JET r(a.v_ + b.v_, typename RX_JET::Raw());
      if constexpr (ORD == 1) {
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NP / 2; ++k) jvp(r.g_)[k] = jvp(a.g_)[k] + jvp(b.g_)[k];
      } else {
        RX_JET_UNROLL
        for (int i = 0; i < NM; ++i) r.g_[i] = a.g_[i] + b.g_[i];
      }
      RX_JET_UNROLL
      for (int k = 0; k < RX_JET::NHP / 2; ++k) jvp(r.h_)[k] = jvp(a.h_)[k] + jvp(b.h_)[k];
      return r;
    }
    RX_JET_T RX_JET_AI RX_JET operator-(const RX_JET& a, const RX_JET& b) {
      RX_JET r(a.v_ - b.v_, typename RX_JET::Raw());
      if constexpr (ORD == 1) {
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NP / 2; ++k) jvp(r.g_)[k] = jvp(a.g_)[k] - jvp(b.g_)[k];
      } else {
        RX_JET_UNROLL
        for (int i = 0; i < NM; ++i) r.g_[i] = a.g_[i] - b.g_[i];
      }
      RX_JET_UNROLL
      for (int k = 0; k < RX_JET::NHP / 2; ++k) jvp(r.h_)[k] = jvp(a.h_)[k] - jvp(b.h_)[k];
      return r;
    }
    RX_JET_T RX_JET_AI RX_JET operator*(const RX_JET& a, double b) {
      RX_JET r(a.v_ * b, typename RX_JET::Raw());
      if constexpr (ORD == 1) {
        const jv2 sb = jsplat(b);
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NP / 2; ++k) jvp(r.g_)[k] = jvp(a.g_)[k] * sb;
      } else {
        RX_JET_UNROLL
        for (int i = 0; i < NM; ++i) r.g_[i] = a.g_[i] * b;
      }
      {
        const jv2 sb = jsplat(b);
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NHP / 2; ++k) jvp(r.h_)[k] = jvp(a.h_)[k] * sb;
      }
      return r;
    }
    RX_JET_T RX_JET_AI RX_JET operator*(double a, const RX_JET& b) { return b * a; }
    RX_JET_T RX_JET_AI RX_JET operator*(const RX_JET& a, const RX_JET& b) {
      RX_JET r(a.v_ * b.v_, typename RX_JET::Raw());
      if constexpr (ORD == 1) {
        const jv2 av = jsplat(a.v_), bv = jsplat(b.v_);
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NP / 2; ++k) jvp(r.g_)[k] = jvp(a.g_)[k] * bv + av * jvp(b.g_)[k];
      } else {
        const jv2 av = jsplat(a.v_), bv = jsplat(b.v_);
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NHP / 2; ++k) jvp(r.h_)[k] = jvp(a.h_)[k] * bv + av * jvp(b.h_)[k];
        int p = 0;
        RX_JET_UNROLL
        for (int i = 0; i < NM; ++i) {
          r.g_[i] = a.g_[i] * b.v_ + a.v_ * b.g_[i];
          const jv2 ai = jsplat(a.g_[i]), bi = jsplat(b.g_[i]);
          int j = i;
          RX_JET_UNROLL
          for (; j + 1 < NM; j += 2, p += 2) {
            const jv2 cross = ai * jvp(b.g_ + j)[0] + bi * jvp(a.g_ + j)[0];
            jvp(r.h_ + p)[0] += cross;
          }
          RX_JET_UNROLL
          for (; j < NM; ++j, ++p) r.h_[p] += a.g_[i] * b.g_[j] + a.g_[j] * b.g_[i];
        }
      }
      return r;
    }
    // y += a * b without the product temporary (the operators' arithmetic, the Hessian
    // lanes summed in a different order)
    RX_JET_T RX_JET_AI void madd(RX_JET& y, const RX_JET& a, const RX_JET& b) {
      const jv2 av = jsplat(a.v_), bv = jsplat(b.v_);
      if constexpr (ORD == 1) {
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NP / 2; ++k) jvp(y.g_)[k] += jvp(a.g_)[k] * bv + av * jvp(b.g_)[k];
      } else {
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NHP / 2; ++k) jvp(y.h_)[k] += jvp(a.h_)[k] * bv + av * jvp(b.h_)[k];
        int p = 0;
        RX_JET_UNROLL
        for (int i = 0; i < NM; ++i) {
          y.g_[i] += a.g_[i] * b.v_ + a.v_ * b.g_[i];
          const jv2 ai = jsplat(a.g_[i]), bi = jsplat(b.g_[i]);
          int j = i;
          RX_JET_UNROLL
          for (; j + 1 < NM; j += 2, p += 2) jvp(y.h_ + p)[0] += ai * jvp(b.g_ + j)[0] + bi * jvp(a.g_ + j)[0];
          RX_JET_UNROLL
          for (; j < NM; ++j, ++p) y.h_[p] += a.g_[i] * b.g_[j] + a.g_[j] * b.g_[i];
        }
      }
      y.v_ += a.v_ * b.v_;
    }

    RX_JET_T RX_JET_AI RX_JET operator+(const RX_JET& a, double b) { RX_JET r = a; r.v_ += b; return r; }
    RX_JET_T RX_JET_AI RX_JET operator+(double a, const RX_JET& b) { return b + a; }
    RX_JET_T RX_JET_AI RX_JET operator-(const RX_JET& a, double b) { return a + (-b); }
    RX_JET_T RX_JET_AI RX_JET operator-(const RX_JET& a) { return a * -1.0; }
    RX_JET_T RX_JET_AI RX_JET operator-(double a, const RX_JET& b) { return (-b) + a; }
    RX_JET_T RX_JET_AI RX_JET operator+(const RX_JET& a) { return a; }
    RX_JET_T RX_JET_AI RX_JET inv(const RX_JET& b) {
      const double r = 1.0 / b.v_;
      return jetLift(b, r, -r * r, 2.0 * r * r * r);
    }
    // quotients: the value is the plain quotient, as fvar's
    RX_JET_T RX_JET_AI RX_JET operator/(const RX_JET& a, const RX_JET& b) {
      if constexpr (ORD == 1) {  // g = (a.g - q b.g) / b.v: one reciprocal, no jet product
        const double q = a.v_ / b.v_, ri = 1.0 / b.v_;
        RX_JET r(q, typename RX_JET::Raw());
        const jv2 sq = jsplat(q), sr = jsplat(ri);
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NP / 2; ++k) jvp(r.g_)[k] = (jvp(a.g_)[k] - sq * jvp(b.g_)[k]) * sr;
        return r;
      } else {
        RX_JET r = a * inv(b);
        r.v_ = a.v_ / b.v_;
        return r;
      }
    }
    // a / b with ib = inv(b) built once: the product of the operator/ above, the value the plain quotient
    template <int NM> RX_JET_AI jet<NM, 2> divInv(const jet<NM, 2>& a, const jet<NM, 2>& ib, double bv) {
      jet<NM, 2> r = a * ib;
      r.v_ = a.v_ / bv;
      return r;
    }
    RX_JET_T RX_JET_AI RX_JET operator/(double a, const RX_JET& b) {
      RX_JET r = inv(b) * a;
      r.v_ = a / b.v_;
      return r;
    }
    RX_JET_T RX_JET_AI RX_JET operator/(const RX_JET& a, double b) {
      RX_JET r(a.v_ / b, typename RX_JET::Raw());
      if constexpr (ORD == 1) {
        const jv2 sb = jsplat(b);
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NP / 2; ++k) jvp(r.g_)[k] = jvp(a.g_)[k] / sb;
      } else {
        RX_JET_UNROLL
        for (int i = 0; i < NM; ++i) r.g_[i] = a.g_[i] / b;
      }
      {
        const jv2 sb = jsplat(b);
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NHP / 2; ++k) jvp(r.h_)[k] = jvp(a.h_)[k] / sb;
      }
      return r;
    }

    RX_JET_T RX_JET_AI RX_JET& operator+=(RX_JET& a, const RX_JET& b) {
      a.v_ += b.v_;
      if constexpr (ORD == 1) {
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NP / 2; ++k) jvp(a.g_)[k] += jvp(b.g_)[k];
      } else {
        RX_JET_UNROLL
        for (int i = 0; i < NM; ++i) a.g_[i] += b.g_[i];
      }
      RX_JET_UNROLL
      for (int k = 0; k < RX_JET::NHP / 2; ++k) jvp(a.h_)[k] += jvp(b.h_)[k];
      return a;
    }
    RX_JET_T RX_JET_AI RX_JET& operator-=(RX_JET& a, const RX_JET& b) {
      a.v_ -= b.v_;
      if constexpr (ORD == 1) {
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NP / 2; ++k) jvp(a.g_)[k] -= jvp(b.g_)[k];
      } else {
        RX_JET_UNROLL
        for (int i = 0; i < NM; ++i) a.g_[i] -= b.g_[i];
      }
      RX_JET_UNROLL
      for (int k = 0; k < RX_JET::NHP / 2; ++k) jvp(a.h_)[k] -= jvp(b.h_)[k];
      return a;
    }
    RX_JET_T RX_JET_AI RX_JET& operator+=(RX_JET& a, double b) { a.v_ += b; return a; }
    RX_JET_T RX_JET_AI RX_JET& operator-=(RX_JET& a, double b) { a.v_ -= b; return a; }
    RX_JET_T RX_JET_AI RX_JET& operator*=(RX_JET& a, const RX_JET& b) { a = a * b; return a; }
    RX_JET_T RX_JET_AI RX_JET& operator*=(RX_JET& a, double b) { a = a * b; return a; }
    RX_JET_T RX_JET_AI RX_JET& operator/=(RX_JET& a, const RX_JET& b) { a = a / b; return a; }
    RX_JET_T RX_JET_AI RX_JET& operator/=(RX_JET& a, double b) { a = a / b; return a; }

    // comparisons look at the value only, as fvar's
#define RX_JET_CMP(OP)                                                                  \
    RX_JET_T RX_JET_AI bool operator OP (const RX_JET& a, const RX_JET& b) { return a.v_ OP b.v_; } \
    RX_JET_T RX_JET_AI bool operator OP (const RX_JET& a, double b) { return a.v_ OP b; }           \
    RX_JET_T RX_JET_AI bool operator OP (double a, const RX_JET& b) { return a OP b.v_; }
    RX_JET_CMP(<)
    RX_JET_CMP(>)
    RX_JET_CMP(<=)
    RX_JET_CMP(>=)
    RX_JET_CMP(==)
    RX_JET_CMP(!=)
#undef RX_JET_CMP

    RX_JET_T RX_JET_AI RX_JET exp(const RX_JET& a) {
      const double e = std::exp(a.v_);
      return jetLift(a, e, e, e);
    }
    RX_JET_T RX_JET_AI RX_JET sqrt(const RX_JET& a) {
      const double s = std::sqrt(a.v_);
      return jetLift(a, s, 0.5 / s, -0.25 / (s * a.v_));
    }
    RX_JET_T RX_JET_AI RX_JET log(const RX_JET& a) {
      const double n = std::numeric_limits<double>::quiet_NaN();
      if (a.v_ < 0.0) return jetLift(a, n, n, n);
      return jetLift(a, std::log(a.v_), 1.0 / a.v_, -1.0 / (a.v_ * a.v_));
    }
    RX_JET_T RX_JET_AI RX_JET square(const RX_JET& a) { return jetLift(a, a.v_ * a.v_, 2.0 * a.v_, 2.0); }
    RX_JET_T RX_JET_AI RX_JET pow(const RX_JET& a, double b) {
      return jetLift(a, std::pow(a.v_, b), b * std::pow(a.v_, b - 1.0), b * (b - 1.0) * std::pow(a.v_, b - 2.0));
    }
    RX_JET_T RX_JET_AI RX_JET pow(const RX_JET& a, const RX_JET& b) {
      RX_JET r = exp(b * log(a));
      r.v_ = std::pow(a.v_, b.v_);
      return r;
    }
    RX_JET_T RX_JET_AI RX_JET pow(double a, const RX_JET& b) {
      RX_JET r = exp(b * std::log(a));
      r.v_ = std::pow(a, b.v_);
      return r;
    }
    // fabs/abs: fvar's branch structure (value and derivative flip with the sign)
    RX_JET_T RX_JET_AI RX_JET fabs(const RX_JET& a) {
      if (std::isnan(a.v_)) {
        const double n = std::numeric_limits<double>::quiet_NaN();
        return jetLift(a, std::fabs(a.v_), n, n);
      }
      if (a.v_ > 0.0) return a;
      if (a.v_ < 0.0) return -a;
      return RX_JET(0.0);
    }
    RX_JET_T RX_JET_AI RX_JET abs(const RX_JET& a) { return fabs(a); }
    RX_JET_T RX_JET_AI double value_of(const RX_JET& a) { return a.v_; }
#undef RX_JET
#undef RX_JET_UNROLL
#undef RX_JET_AI
#undef RX_JET_T

  }
}

namespace std {
  template <int NM, int ORD>
  struct numeric_limits<stan::math::jet<NM, ORD> > : public numeric_limits<double> {};
}

namespace Eigen {
  // The costs are deliberately those of stan's fvar (Eigen_NumTraits.hpp), not
  // scaled by the width: Eigen uses them to decide how far to unroll a small
  // matrix product, and a different unrolling reassociates the sum.
  template <int NM, int ORD>
  struct NumTraits<stan::math::jet<NM, ORD> > : GenericNumTraits<stan::math::jet<NM, ORD> > {
    enum {
      RequireInitialization = 1,
      ReadCost = 2 * NumTraits<double>::ReadCost,
      AddCost = 2 * NumTraits<double>::AddCost,
      MulCost = 3 * NumTraits<double>::MulCost + NumTraits<double>::AddCost
    };
    static int digits10() { return std::numeric_limits<double>::digits10; }
  };
  template <int NM, int ORD, typename BinaryOp>
  struct ScalarBinaryOpTraits<stan::math::jet<NM, ORD>, double, BinaryOp> {
    typedef stan::math::jet<NM, ORD> ReturnType;
  };
  template <int NM, int ORD, typename BinaryOp>
  struct ScalarBinaryOpTraits<double, stan::math::jet<NM, ORD>, BinaryOp> {
    typedef stan::math::jet<NM, ORD> ReturnType;
  };
  template <int NM, int ORD, typename BinaryOp>
  struct ScalarBinaryOpTraits<stan::math::jet<NM, ORD>, int, BinaryOp> {
    typedef stan::math::jet<NM, ORD> ReturnType;
  };
  template <int NM, int ORD, typename BinaryOp>
  struct ScalarBinaryOpTraits<int, stan::math::jet<NM, ORD>, BinaryOp> {
    typedef stan::math::jet<NM, ORD> ReturnType;
  };
}
#endif
