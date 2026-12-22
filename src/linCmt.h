#ifndef __LINCMT_H__
#define __LINCMT_H__

#include "macros2micros.h"
#include "solComp.h"
#include "linCmtJet.h"
#include "linCmtKernel.h"
#include "linCmtDiffConstant.h"
#include "lcHost.h"
#include <cstring>
// This StanHeaders' <stan/math.hpp> (pulled in by macros2micros.h) only
// includes the reverse-mode library, so forward-mode AD (stan::math::fvar,
// used by linCmtFwdJac) must be requested explicitly, after the reverse-mode
// include above. We pull in only the specific forward-mode functions the
// analytic linCmt kernels and macros2micros use, rather than the whole
// stan/math/fwd/fun.hpp -- the latter drags in gamma_q.hpp, which in this
// StanHeaders/BH packaging references boost::math::digamma without a clean
// declaration and fails to compile.
#include <stan/math/fwd/core.hpp>
#include <stan/math/fwd/meta.hpp>
#include <stan/math/fwd/fun/value_of.hpp>
#include <stan/math/fwd/fun/value_of_rec.hpp>
#include <stan/math/fwd/fun/exp.hpp>
#include <stan/math/fwd/fun/sqrt.hpp>
#include <stan/math/fwd/fun/square.hpp>
#include <stan/math/fwd/fun/log.hpp>
#include <stan/math/fwd/fun/pow.hpp>
#include <stan/math/fwd/fun/acos.hpp>
#include <stan/math/fwd/fun/cos.hpp>
#include <stan/math/fwd/fun/sin.hpp>
#include <stan/math/fwd/fun/atan2.hpp>
#include <stan/math/fwd/fun/fabs.hpp>
#include <stan/math/fwd/fun/abs.hpp>
// Forward-mode specialization of apply_scalar_unary so vectorized calls like
// stan::math::exp(eigenVectorOfFvar) in macros2micros resolve for fvar.
#include <stan/math/fwd/functor/apply_scalar_unary.hpp>


#define min2( a , b )  ( (a) < (b) ? (a) : (b) )
#define max2( a , b )  ( (a) > (b) ? (a) : (b) )


// Global linear compartment model parameters:
// p1, v, p2, p3, p3, p4, ka

namespace stan {
  namespace math {
    using std::exp;
    using stan::math::exp;
    using std::sqrt;
    using stan::math::sqrt;
    using std::pow;
    using stan::math::pow;
    using std::acos;
    using stan::math::acos;
    using std::cos;
    using stan::math::cos;

    // For every ODE solving step, we need to:
    //
    // #1.  Reset the global linear compartment model parameters.
    //
    // #2.  Restore the Alast with gradients (if supported by method)
    //
    // #3.  This can be called as many times as needed with ODE, as if
    //      it were simply a function
    //
    // #4.  On the last call, we need to save the last

    // In the derivation used in https://doi.org/10.12793/tcp.2019.27.2.43
    // the expression for the Ka contribution (Eq 9, Eq 13 and Eq 33) is given by
    //
    // Ka*Xg(0)*exp(-Ka*t)
    //
    // This is true as long as there is not an infusion in the depot
    //
    // When there is an infusion (Rg) in the depot the ka would be:
    //
    // Ka*[Kg(0)*exp(-Ka*t) + Rg/ka*(1-exp(-Ka*t))]
    //
    // as implied by equation #12 (which is the eq in the bracket)
    //
    // expanding this becomes:
    //
    // (Ka*Kg(0) - Rg)*exp(-Ka*t) + Rg
    //
    // Both Ka*Kg(0) and Ka*kg(0)-Rg in general are not dependent on
    // time.  Also Rg is simply a time invariant constant
    //
    // Which means to get equations where infusions into a depot are supported
    // You need to simply change 2 items:
    //
    // - in Eq 11, 32 and 41 you change Ka*Kg(0) to (Ka*Kg(0)- Rg)
    //
    // - in Eq 11, 32 and 41 you change R to (R+Rg)
    //
    // This was observed after solving a few systems manually
    //

    struct linCmtStan {
      int ncmt_, oral0_, trans_, id_;
      int off_ = 0;  // turned-off compartments of the row being solved (lck::Micro::off)
      double *rate_; // This comes from the ode system
      double *A_;    // This comes from the ode system
      double *Asave_; // This comes from the ode system
      double dt_;
      const bool grad_;
      double tinf_ = 0.0;
      double tau_ = 0.0;
      double bolusAmt_ = 0.0;
      int bolusCmt_ = 0;
      int type_ = 0;
      int numDiff_ = 0;
      long long shapeKey_ = 0;  // the four shape fields packed (isSame is one compare)
      static long long packShape(int ncmt, int oral0, int trans, int numDiff) {
        return ((long long)numDiff << 24) | ((long long)trans << 16) | ((long long)oral0 << 8) | ncmt;
      }

      bool isAD_ = false;
      bool scaleSetup_ = false;
      double suspect_ = 1e-6;
      int forwardMax_ = 3;

      Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> J_;
      Eigen::Matrix<double, Eigen::Dynamic, 1> AlastA_;
      Eigen::Matrix<double, Eigen::Dynamic, 1> yp_;
      Eigen::Matrix<double, Eigen::Dynamic, 2> g_;

      Eigen::Matrix<double, Eigen::Dynamic, 1> trueTheta_;
      Eigen::Matrix<double, Eigen::Dynamic, 1> scaleC_;
      Eigen::Matrix<double, Eigen::Dynamic, 1> initPar_;

      Eigen::Matrix<double, Eigen::Dynamic, 1> fx_;
      bool fxIsZero_ = false;
      int sensV1_ = -1;

      // Persistent forward-mode work buffers (linCmtFwdJac): sized lazily
      // per row via resize() (a no-op at the same size), so the p seed
      // passes and the row itself make no heap allocations.
      Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> fwdJ_;
      Eigen::Matrix<double, Eigen::Dynamic, 1> fwdA_;
      Eigen::Matrix<stan::math::fvar<double>, Eigen::Dynamic, 1> fwdThetaF_;
      Eigen::Matrix<stan::math::fvar<double>, Eigen::Dynamic, 1> fwdFullTheta_;
      Eigen::Matrix<stan::math::fvar<double>, Eigen::Dynamic, 1> fwdYp_;
      Eigen::Matrix<stan::math::fvar<double>, Eigen::Dynamic, 1> fwdRet_;
      Eigen::Matrix<stan::math::fvar<double>, Eigen::Dynamic, 2> fwdG_;


      // The theta-only part of a second-order or multi-direction pass: the full
      // theta as the pass's number type and the kernel's disposition.  Built
      // once per subject and theta; the key says when it is stale (theta, the
      // seeds, the fixed parameters or the model changed).
      // fixed-size key (at most 2 + 1 + 7 + 7 entries): no heap, no growth check
      struct CtxKey {
        int n;
        double v[24];
        CtxKey() : n(0) {}
        void clear() { n = 0; }
        void push_back(double x) { v[n++] = x; }
        void append(const double *x, int k) { memcpy(v + n, x, (size_t)k*sizeof(double)); n += k; }
        // bitwise: a NaN key entry matches itself (one rebuild fewer), -0 and +0 differ (never wrong)
        bool operator==(const CtxKey& o) const {
          return n == o.n && memcmp(v, o.v, (size_t)n*sizeof(double)) == 0;
        }
      };
      template <typename T> struct ThetaCtx {
        bool ok;
        CtxKey key;
        Eigen::Matrix<T, Eigen::Dynamic, 1> th, yp, ret;  // yp, ret: the pass's buffers
        lck::Disp<T> dp;
        lck::PropCache<T> pc;  // per-dt divided differences (dual and Hessian pass)
        T vc;
        ThetaCtx() : ok(false) {}
      };
      // one Hessian context per jet width (the driver takes the smallest
      // width that holds the differentiated directions)
      ThetaCtx<stan::math::jet2<3> > hessCtx3_;
      ThetaCtx<stan::math::jet2<5> > hessCtx5_;
      ThetaCtx<stan::math::jet2<7> > hessCtx7_;
      ThetaCtx<double> valueCtx_;  // valuePass
      template <int NM> ThetaCtx<stan::math::jet2<NM> >& hessCtx() {
        if constexpr (NM == 3) return hessCtx3_;
        else if constexpr (NM == 5) return hessCtx5_;
        else return hessCtx7_;
      }
      ThetaCtx<stan::math::dualN<3> > dualCtx3_;
      ThetaCtx<stan::math::dualN<5> > dualCtx5_;
      ThetaCtx<stan::math::dualN<7> > dualCtx7_;
      template <int N> ThetaCtx<stan::math::dualN<N> >& dualCtx() {
        if constexpr (N == 3) return dualCtx3_;
        else if constexpr (N == 5) return dualCtx5_;
        else return dualCtx7_;
      }
      // the value rows' context (linCmtA): disposition and per-dt entries of the last theta
      ThetaCtx<double> valCtx_;
      CtxKey ctxKey_;

      double c1_, c2_;

      //' The initialization of this class
      //'
      //' @param ncmt The number of compartments
      //'
      //' @param oral0 A indicator of 0 or 1 saying if this was an oral dose
      //'
      //' @param trans the transformation id
      //'
      //' @param grad A boolean saying if this is a gradient calculation
      //'
      //' @param type The type of steady-state calculation
      //'
      //' @param numDiff The number Jacobian differences calculated
      //'
      linCmtStan(const int ncmt,
                 const int oral0,
                 const int trans,
                 const bool grad,
                 const int type,
                 const int numDiff) :
        ncmt_(ncmt),
        oral0_(oral0),
        trans_(trans),
        grad_(grad),
        type_(type),
        numDiff_(numDiff),
        shapeKey_(packShape(ncmt, oral0, trans, numDiff))
      { }

      //' The initialization of this class without arguments
      //'
      linCmtStan() :
        ncmt_(0),
        oral0_(0),
        trans_(0),
        grad_(false),
        type_(0),
        numDiff_(0),
        shapeKey_(packShape(0, 0, 0, 0))
      { }

      // This resents the flags so that scales ar
      void resetFlags() {
        isAD_ = false;
        scaleSetup_ = false;
        fxIsZero_ = false;
        sensV1_ = -1;
      }

      void setId(const int id) {
        id_ = id;
      }

      void setForwardOpts(double suspect, int forwardMax) {
        suspect_ = suspect;
        forwardMax_ = forwardMax;
      }

      // This will get the initial parameter value
      // when the linear compartment structure is setup.
      Eigen::Matrix<double, Eigen::Dynamic, 1> initPar() {
        return initPar_;
      }

      double initPar(int which) {
        return (initPar_(which, 0) - c1_)/c2_;
      }

      int parDepV1(int i) {
        return (i == sensV1_ && !amtDepV1());
      }


      // set the steady-state help

      //' Set the current Steady-state type
      //'
      //' @param type The type of steady-state calculation
      //'
      void setSsType(const int type) {
        type_ = type;
      }

      //' Resize the model
      //'
      void resizeModel() {
        J_.resize(ncmt_ + oral0_, getNpars());
        AlastA_.resize(ncmt_ + oral0_);
      }

      //' Set the model type
      //'
      //' @param ncmt The number of compartments
      //'
      //' @param oral0 A indicator of 0 or 1 saying if this was an oral dose
      //'
      //' @param trans the translation type for the model
      //'
      //' @param type The type of steady-state calculation
      //'
      //' @param numDiff The number of differenes calculated for Jacobians
      //'
      void setModelType(const int ncmt, const int oral0, const int trans, const int type,
                        const int numDiff) {
        ncmt_ = ncmt;
        oral0_ = oral0;
        trans_ = trans;
        type_  = type;
        numDiff_ = numDiff;
        shapeKey_ = packShape(ncmt, oral0, trans, numDiff);
        if (grad_) {
          resizeModel();
        }
      }

      // The ndiff bits that belong to this model's parameters.  A mask with
      // none of them (say only ka for a model without a depot) selects no
      // direction; reading it literally left the sensitivity block empty and
      // the value read from memory nobody wrote, so it means "every
      // parameter", as ndiff = 0 does.
      int effDiff() const {
        int mask = diffP1 | diffV1;
        if (ncmt_ >= 2) mask |= diffP2 | diffP3;
        if (ncmt_ >= 3) mask |= diffP4 | diffP5;
        if (oral0_) mask |= diffKa;
        int nd = numDiff_ & mask;
        return nd != 0 ? nd : mask;
      }

      //' Get the number of sensitivity parameters
      //'
      //' @return The number of sensitivity parameters
      //'
      int numSens() {
        if (numDiff_ == 0) {
          return 2*ncmt_ + 1;
        }
        const int nd = effDiff();
        int ka = (diffKa & nd) != 0;
        int p1 = (diffP1 & nd) != 0;
        int v1 = (diffV1 & nd) != 0;
        int p2 = (diffP2 & nd) != 0;
        int p3 = (diffP3 & nd) != 0;
        int p4 = (diffP4 & nd) != 0;
        int p5 = (diffP5 & nd) != 0;
        int sw = ncmt_ + 10*oral0_;
        switch (sw) {
        case 11: return ka+p1+v1;
        case 12: return ka+p1+v1+p2+p3;
        case 13: return ka+p1+v1+p2+p3+p4+p5;
        case 1: return p1+v1;
        case 2: return p1+v1+p2+p3;
        case 3: return p1+v1+p2+p3+p4+p5;
        }
        return 0;
      }

      double Rx_pow_di(double base, double exp) {
        if (exp == 2) {
          return base * base;
        }
        if (base == 0 && exp < 0) {
          return 0.0;
        }
        return pow(base, exp);
      }

      double _div0(double x) {
        if (x == 0.0) {
          return 1e-10; // avoid division by zero
        }
        return x;
      }

      //' This sets up the sensitivity theta
      //'
      //' This assumes that sensTheta will be updated as well as `i` and
      //' `j` or `mn` or `mx`
      //'
      //' @param d The integer that helps if this is a sensitivity parameter
      //'      that we will estimate the gradient of... (binary & determines if it is)
      //'
      //' @param theta The full, un-scaled parameter for the linear compartment model.
      //'
      //' @param sensTheta The sensitivity theta parameter that will be updated.  This
      //'      will be scaled.
      //'
      //' @param nd the current sensitivity number that determines which parameters
      //'    the gradient is provedid
      //'
      //' @param i The current index of the sensitivity parameter being updated
      //'
      //' @param j The current index of the theta parameter being queried for
      //'        sensitivity parameter.
      //'
      //' @param mn The minimum value of the sensitivity parameter.
      //'
      //' @param mx The maximum value of the sensitivity parameter.
      //'
      //'  This also updates `initPar_` and `scaleC_` for scaling.
      //'
      //'  If the scaling is already setup, (scaleSetup_ == true) then
      //'  the scaled sensitivity is calculated.
      //'
      // theta binds a Map or a Matrix without copying (Eigen::Ref): this is
      // called once per parameter per linCmtB() call, so a by-value Matrix
      // here was one heap allocation per element per row.
      void sensThetaElt(int d,
                        const Eigen::Ref<const Eigen::Matrix<double, Eigen::Dynamic, 1>>& theta,
                        Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1>>& sensTheta,
                        int nd, int& i, int& j,
                        double &mn, double &mx, double *scale,
                        bool &unscaled) {
        if ((nd & d) != 0) {
          // mn = min2(scale->initPar[k],mn);
          // mx = max2(scale->initPar[k],mx);
          if (isAD_) {
            sensTheta(i, 0) = theta(j, 0);
          } else {
            if (scaleSetup_) {
              sensTheta(i, 0) =
                (theta(j, 0) - initPar_(i, 0))/scaleC_(i, 0) +
                (initPar_(i, 0) - c1_)/c2_;
            } else {
              initPar_(i, 0) = theta(j, 0);
              scaleC_(i, 0) = 1.0;

              switch (d) {
              case diffP1:
                if (scale[0] > 0) {
                  scaleC_(i, 0) *= scale[0];
                } else {
                  unscaled = true;
                }
                break;
              case diffV1:
                if (scale[1] > 0) {
                  scaleC_(i, 0) *= scale[1];
                } else {
                  unscaled = true;
                }
                break;
              case diffP2:
                if (scale[2] > 0) {
                  scaleC_(i, 0) *= scale[2];
                } else {
                  unscaled = true;
                }
                break;
              case diffP3:
                if (scale[3] > 0) {
                  scaleC_(i, 0) *= scale[3];
                } else {
                  unscaled = true;
                }
                break;
              case diffP4:
                if (scale[4] > 0) {
                  scaleC_(i, 0) *= scale[4];
                } else {
                  unscaled = true;
                }
                break;
              case diffP5:
                if (scale[5] > 0) {
                  scaleC_(i, 0) *= scale[5];
                } else {
                  unscaled = true;
                }
                break;
              case diffKa:
                if (scale[6] > 0) {
                  scaleC_(i, 0) *= scale[6];
                } else {
                  unscaled = true;
                }
                break;
              }
              mn = min2(theta(j, 0), mn);
              mx = max2(theta(j, 0), mx);
            }
          }
          i++;
        }
        j++;
      }

      void sensThetaElt(int d,
                        const Eigen::Ref<const Eigen::Matrix<double, Eigen::Dynamic, 1>>& theta,
                        Eigen::Matrix<double, Eigen::Dynamic, 1>& sensThetaIn,
                        int nd, int& i, int& j,
                        double &mn, double &mx, double *scale,
                        bool &unscaled) {
        Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1>> sensTheta(sensThetaIn.data(), sensThetaIn.size());
        sensThetaElt(d, theta, sensTheta, nd, i, j, mn, mx, scale, unscaled);
      }

      //' Get the sensitivity theta parameters
      //'
      //' This is used for the Jacobian using stan math; this allows the
      //' full theta to be the calculation, but have a narrowed number of parameters
      //' for a Jacobian calculation.
      //'
      //' @param theta -- full theta matrix
      //'
      //' @param sensTheta -- The sensitivity theta matrix
      //'
      //' @param isAD -- A boolean saying if this is an Automatic Differentiation (AD)
      //'         calculation
      //'
      void sensTheta(Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1>> theta,
                     Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1>>& sensTheta,
                     bool isAD, double *scale) {
        trueTheta_ = theta;
        isAD_ = isAD;
        if (ncmt_ < 1 || ncmt_ > 3 || (oral0_ != 0 && oral0_ != 1)) {
          Rcpp::stop("Unknown linear compartment model: %d %d", ncmt_, oral0_);
        }
        const int nd = effDiff();
        if (isAD) {
          // AD: an unscaled copy of the requested parameters, in the
          // sensThetaElt() order; this runs on every linCmtB() row.
          static const int bits[6] = {diffP1, diffV1, diffP2, diffP3, diffP4, diffP5};
          const int np = 2*ncmt_;
          int k = 0;
          for (int p = 0; p < np; p++) {
            if ((nd & bits[p]) != 0) sensTheta(k++, 0) = theta(p, 0);
          }
          if (oral0_ && (nd & diffKa) != 0) sensTheta(k, 0) = theta(np, 0);
          return;
        }
        int i = 0, j=0;

        if (!scaleSetup_) {
          // Setup the sizes for scales
          initPar_.resize(sensTheta.size());
          scaleC_.resize(sensTheta.size());
        }

        double mx=R_NegInf, mn = R_PosInf;

        bool unscaled = false;

        static const int bits[6] = {diffP1, diffV1, diffP2, diffP3, diffP4, diffP5};
        for (int p = 0; p < 2*ncmt_; p++) {
          sensThetaElt(bits[p], theta, sensTheta, nd, i, j, mn, mx, scale, unscaled);
        }
        if (oral0_) sensThetaElt(diffKa, theta, sensTheta, nd, i, j, mn, mx, scale, unscaled);
        finishScaleSetup(sensTheta, mn, mx, unscaled);
      }

      // This finishes the scaling setup
      void finishScaleSetup(Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1>>& sensTheta,
                            double mn, double mx, bool unscaled) {
        if (isAD_ || scaleSetup_) return;
        if (unscaled || fabs(mx-mn) < DBL_EPSILON) {
          c1_ = 0.0;
          c2_ = 1.0;
        } else {
          c1_ = (mx+mn)/2.0;
          c2_ = (mx-mn)/2.0;
        }
        for (int i = 0; i < initPar_.size(); i++) {
          sensTheta(i, 0) = (initPar_(i, 0) - c1_)/c2_;
          if (unscaled) {
            scaleC_(i, 0) = 1.0; // No scaling
          }
        }
        // REprintf("scaleC_: nd: %d\n", nd);
        // Rcpp::print(Rcpp::wrap(scaleC_));
        scaleSetup_ = true;
      }


      //' This function changes the sensitivity theta (possibly scaled) to the full theta
      //'
      //' @param d The integer that helps if this is a sensitivity parameter
      //'      that we will estimate the gradient of... (binary & determines if it is)
      //'
      //' @param theta The sensitivity theta
      //'
      //' @param fullTheta The full theta that will be updated.
      //'
      //' @param nd the current sensitivity number that determines which parameters
      //'    the gradient is calculated
      //'
      //' @param i The current index of the sensitivity parameter being updated
      //'
      //' @param j The current index of the full theta parameter being updated
      //'
      void trueThetaElt(int d,
                        const Eigen::Matrix<double, Eigen::Dynamic, 1>& theta,
                        Eigen::Matrix<double, Eigen::Dynamic, 1>& fullTheta,
                        int nd, int& i, int& j) const {
        if ((nd & d) != 0) {
          if (!scaleSetup_) {
            fullTheta(j, 0) = theta(i, 0);
          } else {
            fullTheta(j, 0) =
              (theta(i, 0) - (initPar_(i, 0) - c1_)/c2_)*scaleC_(i, 0) +
              initPar_(i, 0);
          }
          i++;
        } else {
          fullTheta(j, 0) = trueTheta_(j, 0);
        }
        j++;
      }

      //' This function changes the sensitivity theta to the full theta
      //'
      //' This is the same function as above, but applied to the stan::math::var
      //' instead of double
      //'
      void trueThetaElt(int d,
                        const Eigen::Matrix<stan::math::var, Eigen::Dynamic, 1>& theta,
                        Eigen::Matrix<stan::math::var, Eigen::Dynamic, 1>& fullTheta,
                        int &nd, int& i, int& j) const {
        if ((nd & d) != 0) {
          fullTheta(j, 0) = theta(i, 0);
          i++;
        } else {
          fullTheta(j, 0) = trueTheta_(j, 0);
        }
        j++;
      }

      //' Forward-mode (fvar) overload of trueThetaElt; mirrors the var version
      //' (straight passthrough, no scaling) so forward AD differentiates the
      //' identical function the reverse path does.
      void trueThetaElt(int d,
                        const Eigen::Matrix<stan::math::fvar<double>, Eigen::Dynamic, 1>& theta,
                        Eigen::Matrix<stan::math::fvar<double>, Eigen::Dynamic, 1>& fullTheta,
                        int &nd, int& i, int& j) const {
        if ((nd & d) != 0) {
          fullTheta(j, 0) = theta(i, 0);
          i++;
        } else {
          fullTheta(j, 0) = trueTheta_(j, 0);
        }
        j++;
      }

      //' Multi-directional forward-mode (dualN) overload of trueThetaElt;
      //' identical passthrough to the fvar version above, so a dualN pass
      //' differentiates exactly the function the per-direction fvar passes do.
      template <int N>
      void trueThetaElt(int d,
                        const Eigen::Matrix<stan::math::dualN<N>, Eigen::Dynamic, 1>& theta,
                        Eigen::Matrix<stan::math::dualN<N>, Eigen::Dynamic, 1>& fullTheta,
                        int &nd, int& i, int& j) const {
        if ((nd & d) != 0) {
          fullTheta(j, 0) = theta(i, 0);
          i++;
        } else {
          fullTheta(j, 0) = trueTheta_(j, 0);
        }
        j++;
      }

      //' This function checks if the model has amounts that depend on the volume parameter
      bool amtDepV1() {
        int sw = ncmt_ + 10*trans_;
        switch (sw) {
        case 11: // one compartment cl v
        case 102: // A=(*v1), alpha=(*p1), beta=(*p2), B=(*p3)
        case 112: // A1 V1, alpha=(*p1), beta=(*p2), k21
        case 123: // v1, B, C, 3 compartment model
        case 113: // A B and C, alpha, beta, gamma, 3 compartment model
        case 13: // 3 compartment in terms of Cl, V
        case 12: // 2 compartment in terms of Cl, V
          return true;
        case 111: // 1 compartment alpha v
        case 21: // 1 compartment in terms of ks
        case 42: // 2 compartment, alpha, beta k21
        case 52: // 2 compartment, alpha, beta aob
        case 22: // 2 compartment in terms of ks
        case 23: // 3 compartment in terms of ks
          return false;
        }
        return false;
      }

      //' This function changes the sensitivity theta to the full theta
      //' @param theta The sensitivity theta
      //'
      //' @return The full theta
      //'
      template <typename T>
      Eigen::Matrix<T, Eigen::Dynamic, 1>
      trueTheta(const Eigen::Matrix<T, Eigen::Dynamic, 1>& theta) const {
        Eigen::Matrix<T, Eigen::Dynamic, 1> fullTheta(ncmt_*2 + oral0_);
        int nd = effDiff();
        int i = 0, j=0;

        switch (ncmt_) {
        case 1: {
          trueThetaElt(diffP1, theta, fullTheta, nd, i, j);
          trueThetaElt(diffV1, theta, fullTheta, nd, i, j);
          if (oral0_) trueThetaElt(diffKa, theta, fullTheta, nd, i, j);
          return fullTheta;
        }
        case 2: {
          trueThetaElt(diffP1, theta, fullTheta, nd, i, j);
          trueThetaElt(diffV1, theta, fullTheta, nd, i, j);
          trueThetaElt(diffP2, theta, fullTheta, nd, i, j);
          trueThetaElt(diffP3, theta, fullTheta, nd, i, j);
          if (oral0_) trueThetaElt(diffKa, theta, fullTheta, nd, i, j);
          return fullTheta;
        }

        case 3: {
          trueThetaElt(diffP1, theta, fullTheta, nd, i, j);
          trueThetaElt(diffV1, theta, fullTheta, nd, i, j);
          trueThetaElt(diffP2, theta, fullTheta, nd, i, j);
          trueThetaElt(diffP3, theta, fullTheta, nd, i, j);
          trueThetaElt(diffP4, theta, fullTheta, nd, i, j);
          trueThetaElt(diffP5, theta, fullTheta, nd, i, j);
          if (oral0_) trueThetaElt(diffKa, theta, fullTheta, nd, i, j);
          return fullTheta;
        }
        }
        return fullTheta;
      }

      // In-place variant: writes trueTheta result into caller-pre-allocated fullTheta
      template <typename T>
      void trueThetaInplace(const Eigen::Matrix<T, Eigen::Dynamic, 1>& theta,
                            Eigen::Matrix<T, Eigen::Dynamic, 1>& fullTheta) const {
        int nd = effDiff();
        int i = 0, j = 0;
        switch (ncmt_) {
        case 1:
          trueThetaElt(diffP1, theta, fullTheta, nd, i, j);
          trueThetaElt(diffV1, theta, fullTheta, nd, i, j);
          if (oral0_) trueThetaElt(diffKa, theta, fullTheta, nd, i, j);
          return;
        case 2:
          trueThetaElt(diffP1, theta, fullTheta, nd, i, j);
          trueThetaElt(diffV1, theta, fullTheta, nd, i, j);
          trueThetaElt(diffP2, theta, fullTheta, nd, i, j);
          trueThetaElt(diffP3, theta, fullTheta, nd, i, j);
          if (oral0_) trueThetaElt(diffKa, theta, fullTheta, nd, i, j);
          return;
        case 3:
          trueThetaElt(diffP1, theta, fullTheta, nd, i, j);
          trueThetaElt(diffV1, theta, fullTheta, nd, i, j);
          trueThetaElt(diffP2, theta, fullTheta, nd, i, j);
          trueThetaElt(diffP3, theta, fullTheta, nd, i, j);
          trueThetaElt(diffP4, theta, fullTheta, nd, i, j);
          trueThetaElt(diffP5, theta, fullTheta, nd, i, j);
          if (oral0_) trueThetaElt(diffKa, theta, fullTheta, nd, i, j);
          return;
        }
      }

      //' This updates the full Jacobian matrix from the smaller Jacobian
      //'
      //' @param J The full Jacobian matrix
      //'
      //' @param Js The smaller Jacobian matrix only focusing on needed sensitivity
      //'
      void updateJfromJs(Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>& J,
                         const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>& Js) {
        int nd = effDiff();
        int i = 0;
        // A column nobody requested is never differentiated, but saveJac()
        // carries every column into the next row's Alast reconstruction
        // (AlastA = A - J*theta), so it must be a finite 0 there -- the
        // NA the slot starts with would poison the carried state (seen as
        // an all-NA solve after a steady-state row under a partial mask).
        J.setZero();

        static const int bits[6] = {diffP1, diffV1, diffP2, diffP3, diffP4, diffP5};
        const int np = 2*ncmt_;
        for (int p = 0; p < np; p++) {
          if ((nd & bits[p]) != 0) J.col(p) = Js.col(i++);
        }
        if (oral0_ && (nd & diffKa) != 0) J.col(np) = Js.col(i);
      }

      //' Is this linear compartment model the same as the current one?
      //'
      //' @param ncmt number of compartments
      //'
      //' @param oral0 0 or 1 for oral dose
      //'
      //' @param trans the translation indictor
      //'
      //'
      //' @param numDiff the number of differential equations that we
      //         are calculating gradients for.
      //'
      bool isSame(const int ncmt, const int oral0, const int trans,
                  const int numDiff) {
        return shapeKey_ == packShape(ncmt, oral0, trans, numDiff);
      }

      //' Get the number of parameters
      int getNpars() {
        if (oral0_) {
          return 2*ncmt_ + 1;
        } else {
          return 2*ncmt_;
        }
      }

      //' Get the number of compartments
      int getNalast() {
        if (grad_) {
          return ncmt_ + oral0_ + ncmt_*getNpars() + oral0_;
        } else {
          return ncmt_ + oral0_;
        }
        return 0;
      }

      //' Get the number of rate compartments
      int getNrate() {
        return 1 + oral0_;
      }

      // ---- the one modal kernel (linCmtKernel.h) -----------------------------
      // Every route (value, tangent, nested tangent, steady state) runs this one
      // function family on the scalar type T; coinciding rates are exact there.
      template <typename T>
      lck::Micro<T> linCmtMicro(const Eigen::Matrix<T, Eigen::Dynamic, 2>& g, T ka) const {
        return linCmtMicro<T>(g, ka, off_);
      }
      template <typename T>
      lck::Micro<T> linCmtMicro(const Eigen::Matrix<T, Eigen::Dynamic, 2>& g, T ka, int off) const {
        return lck::microOf<T>(ncmt_, oral0_, g, ka, off);
      }

      // Everything the kernel needs of theta, built once per subject and theta.
      template <typename T>
      void linCmtDisp(const Eigen::Matrix<T, Eigen::Dynamic, 2>& g, T ka,
                      lck::Disp<T>& dp) const {
        lck::makeDisp(dp, linCmtMicro<T>(g, ka));
      }

      // One step of dt_ from the amounts yp with the rates rate_ (depot, central).
      template <typename T>
      void linCmtStep(const lck::Disp<T>& dp,
                      const Eigen::Matrix<T, Eigen::Dynamic, 1>& yp,
                      Eigen::Matrix<T, Eigen::Dynamic, 1>& ret,
                      lck::PropCache<T> *pc = NULL) const {
        const int n = ncmt_ + oral0_;
        T y0[lck::MS], y[lck::MS];
        for (int i = 0; i < n; i++) y0[i] = yp(i);
        const double rd = oral0_ ? rate_[0] : 0.0, rc = oral0_ ? rate_[1] : rate_[0];
        if (pc != NULL) lck::propagate(dp, y0, rd, rc, dt_, y, *pc);
        else lck::propagate(dp, y0, rd, rc, dt_, y);
        for (int i = 0; i < n; i++) ret(i) = y[i];
      }

      template <typename T>
      void linCmtStep(const Eigen::Matrix<T, Eigen::Dynamic, 2>& g,
                      const Eigen::Matrix<T, Eigen::Dynamic, 1>& yp, T ka,
                      Eigen::Matrix<T, Eigen::Dynamic, 1>& ret) const {
        lck::Disp<T> dp;
        linCmtDisp<T>(g, ka, dp);
        linCmtStep<T>(dp, yp, ret);
      }

      // The steady states: infinite infusion, infusion (tinf_ every tau_) and
      // bolus (bolusAmt_ into bolusCmt_ every tau_).  NA where the rate or
      // the dosed compartment says there is no solution.
      template <typename T>
      bool linCmtSteadyBolus(const lck::Disp<T>& dp, T* y) const {
        T d[lck::MS];
        for (int i = 0; i < ncmt_ + oral0_; i++) d[i] = 0.0;
        if (!(bolusCmt_ == 0 || (oral0_ == 1 && bolusCmt_ == 1))) return false;
        d[bolusCmt_] = bolusAmt_;
        lck::ssBolus(dp, d, tau_, y);
        return true;
      }

      template <typename T>
      bool linCmtSteadyInf(const lck::Disp<T>& dp, T* y) const {
        // a depot rate wins over a central rate, as the closed forms did
        const double rd = oral0_ && rate_[0] > 0 ? rate_[0] : 0.0;
        const double rc = oral0_ ? (rd > 0 ? 0.0 : rate_[1]) : rate_[0];
        if (!(rd > 0 || rc > 0)) return false;
        if (type_ == linCmtSsInf8) lck::ssInfinite(dp.mc, rd, rc, y);
        else lck::ssInfusion(dp, rd, rc, tinf_, tau_, y);
        return true;
      }

      template <typename T>
      void linCmtSteady(const lck::Disp<T>& dp,
                        Eigen::Matrix<T, Eigen::Dynamic, 1>& ret) const {
        T y[lck::MS];
        const bool ok = type_ == linCmtSsBolus ? linCmtSteadyBolus<T>(dp, y)
                                               : linCmtSteadyInf<T>(dp, y);
        for (int i = 0; i < ncmt_ + oral0_; i++)
          ret(i) = !ok ? T(NA_REAL) : (off_ == lck::OFF_SS && i >= oral0_) ? T(0.0) : y[i];
      }

      // The state a solve of type_ ends in, whatever the number type.
      template <typename T>
      void linCmtKernel(const lck::Disp<T>& dp,
                        const Eigen::Matrix<T, Eigen::Dynamic, 1>& yp,
                        Eigen::Matrix<T, Eigen::Dynamic, 1>& ret,
                        lck::PropCache<T> *pc = NULL) const {
        if (type_ == linCmtNormal) linCmtStep<T>(dp, yp, ret, pc);
        else linCmtSteady<T>(dp, ret);
      }

      template <typename T>
      void linCmtKernel(const Eigen::Matrix<T, Eigen::Dynamic, 2>& g,
                        const Eigen::Matrix<T, Eigen::Dynamic, 1>& yp,
                        T ka,
                        Eigen::Matrix<T, Eigen::Dynamic, 1>& ret) const {
        lck::Disp<T> dp;
        linCmtDisp<T>(g, ka, dp);
        linCmtKernel<T>(dp, yp, ret);
      }

      //' This sets the pointer for the linear compartment model
      //'
      //' @param A is the last amount known
      //'
      //' @param R is the rate
      //'
      //' @param Asave is the double array that will save the amounts
      //'
      //' @return set the pointers
      //'
      void setPtr(double *A, double *R, double *Asave) {
        A_ = A;
        rate_ = R;
        Asave_ = Asave;
      }

      void setSsInf(double tinf, double tau) {
        tinf_ = tinf;
        tau_ = tau;
      }

      void setSsBolus(double bolusAmt, double tau, int bolusCmt) {
        bolusAmt_ = bolusAmt;
        tau_ = tau;
        bolusCmt_ = bolusCmt;
      }

      Eigen::Matrix<double,Eigen::Dynamic, 1> restoreFx(double *A) const {
        // Save A1-A4
        Eigen::Matrix<double, Eigen::Dynamic, 1> Alast(ncmt_ + oral0_, 1);
        for (int i = 0; i < ncmt_ + oral0_; i++) {
          Alast(i, 0) = A[i];
        }
        return Alast;
      }

      // restoreFx() into a caller-owned vector (no allocation once sized).
      void restoreFxTo(const double *A,
                       Eigen::Matrix<double, Eigen::Dynamic, 1> &fx) const {
        fx.resize(ncmt_ + oral0_);
        for (int i = 0; i < ncmt_ + oral0_; i++) {
          fx(i, 0) = A[i];
        }
      }

      Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>
      restoreJac(double *A) const {
        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> J;
        restoreJacTo(A, J);
        return J;
      }

      // restoreJac() into a caller-owned matrix (no allocation once sized).
      void restoreJacTo(const double *A,
                        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> &J) const {
        // Save A1-A4
        J.resize(ncmt_ + oral0_, 2*ncmt_ + oral0_);
        for (int i = oral0_; i < ncmt_ + oral0_; i++) {
          J(i, 0) = A[ncmt_ + oral0_ + (2*ncmt_ + oral0_)*(i-oral0_) + 0];
          J(i, 1) = A[ncmt_ + oral0_ + (2*ncmt_ + oral0_)*(i-oral0_) + 1];
          if (ncmt_ >=2) {
            J(i, 2) = A[ncmt_ + oral0_ + (2*ncmt_ + oral0_)*(i-oral0_) + 2];
            J(i, 3) = A[ncmt_ + oral0_ + (2*ncmt_ + oral0_)*(i-oral0_) + 3];
            if (ncmt_ == 3){
              J(i, 4) = A[ncmt_ + oral0_ + (2*ncmt_ + oral0_)*(i-oral0_) + 4];
              J(i, 5) = A[ncmt_ + oral0_ + (2*ncmt_ + oral0_)*(i-oral0_) + 5];
            }
          }
          if (oral0_) {
            J(i, 2*ncmt_) = A[ncmt_ + oral0_ + (2*ncmt_ + oral0_)*(i-oral0_) + 2*ncmt_];
          }
        }
        // save Ka; for oral only ka affects values
        if (oral0_) {
          for (int i = 0; i < 2*ncmt_; ++i) {
            J(0, i) = 0;
          }
          J(0, 2*ncmt_) = A[ncmt_ + oral0_ + (2*ncmt_ + oral0_)*ncmt_];
        }
      }

      // Double initialization need to be outside of the linCmtStan struct
      Eigen::Matrix<double, Eigen::Dynamic, 1>
      getAlast(const Eigen::Matrix<double, Eigen::Dynamic, 1>& theta) const {
        Eigen::Matrix<double, Eigen::Dynamic, 1> Alast(ncmt_ + oral0_, 1);
        for (int i = oral0_ + ncmt_; i--;){
          Alast(i, 0) = A_[i];
        }
        return Alast;
      }

      // Templated carry-forward Alast reconstruction for AD scalar types.
      // Rebuilds Alast as a differentiable function of theta from the saved
      // Jacobian so the previous interval's parameter sensitivity carries
      // forward. Shared by the reverse (var) and forward (fvar) AD paths so
      // both differentiate the identical function.
      template <typename T>
      Eigen::Matrix<T, Eigen::Dynamic, 1>
      getAlastAD(const Eigen::Matrix<T, Eigen::Dynamic, 1>& theta) const {
        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> J  = restoreJac(&A_[0]);

        Eigen::Matrix<double, Eigen::Dynamic, 1> AlastA(ncmt_ + oral0_, 1);

        Eigen::Matrix<T, Eigen::Dynamic, 1> Alast(ncmt_ + oral0_, 1);

        double p1_ = theta(0, 0).val();
        double v1_ = theta(1, 0).val();
        double p2_, p3_, p4_, p5_, ka_;
        p2_ = p3_ = p4_ = p5_ = ka_ = 0.0;
        if (ncmt_ >= 2) {
          p2_ = theta(2, 0).val();
          p3_ = theta(3, 0).val();
        }
        if (ncmt_ >= 3) {
          p4_ = theta(4, 0).val();
          p5_ = theta(5, 0).val();
        }
        if (oral0_) {
          ka_ = theta(ncmt_*2, 0).val();
        }
        for (int i = 0; i < ncmt_ + oral0_; i++) {
          // Alast Adjusted
          AlastA(i, 0) = A_[i];

          AlastA(i, 0) -= J(i, 0)*p1_;

          AlastA(i, 0) -= J(i, 1)*v1_;

          if (ncmt_ >=2){
            // Adjust alast
            AlastA(i, 0) -= J(i, 2)*p2_;
            AlastA(i, 0) -= J(i, 3)*p3_;
            if (ncmt_ >= 3){
              // Adjust Alast
              AlastA(i, 0) -= J(i, 4) * p4_;
              AlastA(i, 0) -= J(i, 5) * p5_;
            }
          }
          if (oral0_) {
            AlastA(i, 0) -= J(i, 2*ncmt_)*ka_;
          }
        }
        for (int i = oral0_ + ncmt_; i--;){
          Alast(i, 0) = AlastA(i, 0) +
            theta(0, 0)*J(i, 0) +
            theta(1, 0)*J(i, 1);
          if (ncmt_ >= 2) {
            Alast(i, 0) += theta(2, 0)*J(i, 2) +
              theta(3, 0)*J(i, 3);
            if (ncmt_ == 3) {
              Alast(i, 0) += theta(4, 0)*J(i, 4) +
                theta(5, 0)*J(i, 5);
            }
          }
          if (oral0_) {
            Alast(i, 0) += theta(2*ncmt_, 0)*J(i, 2*ncmt_);
          }
        }
        return Alast;
      }

      Eigen::Matrix<stan::math::var, Eigen::Dynamic, 1>
      getAlast(const Eigen::Matrix<stan::math::var, Eigen::Dynamic, 1>& theta) const {
        return getAlastAD<stan::math::var>(theta);
      }

      Eigen::Matrix<stan::math::fvar<double>, Eigen::Dynamic, 1>
      getAlast(const Eigen::Matrix<stan::math::fvar<double>, Eigen::Dynamic, 1>& theta) const {
        return getAlastAD<stan::math::fvar<double> >(theta);
      }

      // In-place variant: writes getAlastAD result into caller-pre-allocated yp.
      // J and AlastA are double buffers pre-allocated by the caller (once per
      // linCmtFwdJac call) to eliminate per-seed heap allocation.
      template <typename T>
      void getAlastADInplace(const Eigen::Matrix<T, Eigen::Dynamic, 1>& theta,
                              const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>& J,
                              const Eigen::Matrix<double, Eigen::Dynamic, 1>& AlastA,
                              Eigen::Matrix<T, Eigen::Dynamic, 1>& yp) const {
        int m = ncmt_ + oral0_;
        for (int i = m; i--;) {
          yp(i, 0) = AlastA(i, 0) + theta(0,0)*J(i,0) + theta(1,0)*J(i,1);
          if (ncmt_ >= 2) {
            yp(i, 0) += theta(2,0)*J(i,2) + theta(3,0)*J(i,3);
            if (ncmt_ == 3) yp(i, 0) += theta(4,0)*J(i,4) + theta(5,0)*J(i,5);
          }
          if (oral0_) yp(i, 0) += theta(2*ncmt_, 0)*J(i, 2*ncmt_);
        }
      }

      void setAlast(Eigen::Matrix<double, Eigen::Dynamic, 1> Alast, const int N) {
        for (int i = 0; i < N; i++) {
          A_[i] = Alast(i, 0);
        }
      }

      void saveJac(const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>& J) {
        // Save A1-A4
        for (int i = oral0_; i < ncmt_ + oral0_; i++) {
          Asave_[ncmt_ + oral0_ + (2*ncmt_ + oral0_)*(i-oral0_) + 0] = J(i, 0);
          Asave_[ncmt_ + oral0_ + (2*ncmt_ + oral0_)*(i-oral0_) + 1] = J(i, 1);
          if (ncmt_ >=2) {
            Asave_[ncmt_ + oral0_ + (2*ncmt_ + oral0_)*(i-oral0_) + 2] = J(i, 2);
            Asave_[ncmt_ + oral0_ + (2*ncmt_ + oral0_)*(i-oral0_) + 3] = J(i, 3);
            if (ncmt_ == 3){
              Asave_[ncmt_ + oral0_ + (2*ncmt_ + oral0_)*(i-oral0_) + 4] = J(i, 4);
              Asave_[ncmt_ + oral0_ + (2*ncmt_ + oral0_)*(i-oral0_) + 5] = J(i, 5);
            }
          }
          if (oral0_) {
            Asave_[ncmt_ + oral0_ + (2*ncmt_ + oral0_)*(i-oral0_) + 2*ncmt_] =
              J(i, 2*ncmt_);
          }
        }
        // save Ka; for oral only ka affects values
        if (oral0_) {
          Asave_[ncmt_ + oral0_ + (2*ncmt_ + oral0_)*ncmt_] =
            J(0, 2*ncmt_);
        }
      }

      // The amounts after the step, for the next row's carry
      void saveAmounts(const Eigen::Matrix<double, Eigen::Dynamic, 1>& fx) {
        for (int i = 0; i < ncmt_ + oral0_; i++) Asave_[i] = fx(i, 0);
      }

      void setRate(double *R) {
        rate_ = R;
      }

      void setDt(double dt) {
        dt_ = dt;
      }

      template <typename T>
      void printDouble(Eigen::Matrix<T, Eigen::Dynamic, 1> ret0) const {
      }

      template <typename T>
      void printDouble(T ret0) const {
      }

      template <typename T>
      void saveAlast(const Eigen::Matrix<T, Eigen::Dynamic, 1>& ret0) const {
        for (int i = 0; i < ncmt_ + oral0_; i++) {
          T smv = ret0(i, 0);
          Asave_[i] = smv.val();
        }
      }

      void linAcalcAlast(const Eigen::Matrix<double, Eigen::Dynamic, 1>& yp,
                         const Eigen::Matrix<double, Eigen::Dynamic, 2>& g,
                         const Eigen::Matrix<double, Eigen::Dynamic, 1>& theta) {
        (void)yp; (void)g;
        // In place: no allocation once yp_/g_ are sized.  The in-place
        // micro-constant conversion is statement for statement the same as
        // macros2micros().
        yp_.resize(ncmt_ + oral0_);
        for (int i = oral0_ + ncmt_; i--;) yp_(i, 0) = A_[i];
        g_.resize(ncmt_, 2);
        stan::math::macros2microsInplace(theta, ncmt_, trans_, g_);
      }

      // For stan Jacobian to work the class needs to take 1 argument
      // (the parameters)
      //
      // Templated evaluation shared by reverse-mode (var) and forward-mode
      // (fvar) AD. operator() below delegates here for var so the reverse path
      // is unchanged; linCmtFwdJac instantiates it on fvar<double> so the
      // forward-mode Jacobian differentiates the identical function.
      template <typename T>
      Eigen::Matrix<T, Eigen::Dynamic, 1>
      evalAD(const Eigen::Matrix<T, Eigen::Dynamic, 1>& thetaIn) const {
        Eigen::Matrix<T, Eigen::Dynamic, 1> theta = trueTheta(thetaIn);
        Eigen::Matrix<T, Eigen::Dynamic, 2> g =
          stan::math::macros2micros(theta, ncmt_, trans_);

        T ka = 0.0;
        if (oral0_) {
          ka = theta[ncmt_*2];
        }
        Eigen::Matrix<T, Eigen::Dynamic, 1> ret0(ncmt_ + oral0_, 1);
        Eigen::Matrix<T, Eigen::Dynamic, 1> yp(ncmt_ + oral0_, 1);
        if (type_ == linCmtNormal) yp = getAlast(theta);
        linCmtKernel<T>(g, yp, ka, ret0);
        saveAlast<T>(ret0);
        return ret0;
      }

      Eigen::Matrix<stan::math::var, Eigen::Dynamic, 1>
      operator()(const Eigen::Matrix<stan::math::var, Eigen::Dynamic, 1>& thetaIn) const {
        return evalAD<stan::math::var>(thetaIn);
      }

      // In-place evalAD: all outputs written into caller-pre-allocated buffers.
      // J and AlastA (double) are pre-computed once per linCmtFwdJac call and
      // passed through so getAlastADInplace makes zero allocations per seed.
      template <typename T>
      void evalADInplace(const Eigen::Matrix<T, Eigen::Dynamic, 1>& thetaIn,
                         Eigen::Matrix<T, Eigen::Dynamic, 1>& fullTheta,
                         Eigen::Matrix<T, Eigen::Dynamic, 2>& g,
                         Eigen::Matrix<T, Eigen::Dynamic, 1>& yp,
                         Eigen::Matrix<T, Eigen::Dynamic, 1>& ret,
                         const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>& J,
                         const Eigen::Matrix<double, Eigen::Dynamic, 1>& AlastA) const {
        trueThetaInplace(thetaIn, fullTheta);
        stan::math::macros2microsInplace(fullTheta, ncmt_, trans_, g);
        T ka = 0.0;
        if (oral0_) ka = fullTheta[ncmt_*2];
        if (type_ == linCmtNormal) getAlastADInplace(fullTheta, J, AlastA, yp);
        linCmtKernel<T>(g, yp, ka, ret);
        saveAlast<T>(ret);
      }

      // The carried amounts' theta-free part, AlastA = A - J theta (th: the full double theta), into fwdA_
      // (with the restored Jacobian in fwdJ_): the double Alast data the
      // seeded passes share.
      void alastReconstruct(const Eigen::Matrix<double, Eigen::Dynamic, 1>& th) {
        const int m = ncmt_ + oral0_;
        restoreJacTo(&A_[0], fwdJ_);
        const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> &J = fwdJ_;
        fwdA_.resize(m);
        Eigen::Matrix<double, Eigen::Dynamic, 1> &AlastA = fwdA_;
        const double p1 = th(0), v1 = th(1);
        const double p2 = ncmt_ >= 2 ? th(2) : 0.0, p3 = ncmt_ >= 2 ? th(3) : 0.0;
        const double p4 = ncmt_ >= 3 ? th(4) : 0.0, p5 = ncmt_ >= 3 ? th(5) : 0.0;
        const double ka = oral0_ ? th(ncmt_*2) : 0.0;
        for (int i = 0; i < m; i++) {
          AlastA(i, 0) = A_[i] - J(i,0)*p1 - J(i,1)*v1;
          if (ncmt_ >= 2) AlastA(i, 0) -= J(i,2)*p2 + J(i,3)*p3;
          if (ncmt_ >= 3) AlastA(i, 0) -= J(i,4)*p4 + J(i,5)*p5;
          if (oral0_) AlastA(i, 0) -= J(i, 2*ncmt_)*ka;
        }
      }

      // Forward-mode AD Jacobian: pre-allocates ALL work buffers once per call.
      // Reduces per-linCmtFwdJac heap allocations from p*(~5 fvar + 2 double)
      // to a fixed 5 fvar + 2 double, eliminating ~22% malloc/free overhead.
      void linCmtFwdJac(const Eigen::Matrix<double, Eigen::Dynamic, 1>& thetaIn,
                        Eigen::Matrix<double, Eigen::Dynamic, 1>& fx,
                        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>& Js) {
        typedef stan::math::fvar<double> fv;
        int p = thetaIn.size();
        int m = ncmt_ + oral0_;
        int nFull = ncmt_*2 + oral0_;

        // Pre-compute double Alast data ONCE (same for all seed directions)
        alastReconstruct(trueTheta<double>(thetaIn));
        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> &J = fwdJ_;
        Eigen::Matrix<double, Eigen::Dynamic, 1> &AlastA = fwdA_;

        // Persistent fvar work buffers (resize is a no-op at the same size)
        fwdThetaF_.resize(p); fwdFullTheta_.resize(nFull);
        fwdYp_.resize(m); fwdRet_.resize(m); fwdG_.resize(ncmt_, 2);
        Eigen::Matrix<fv, Eigen::Dynamic, 1> &thetaF = fwdThetaF_,
          &fullTheta = fwdFullTheta_, &yp = fwdYp_, &ret = fwdRet_;
        Eigen::Matrix<fv, Eigen::Dynamic, 2> &g = fwdG_;

        for (int j = 0; j < p; j++) thetaF(j, 0) = fv(thetaIn(j, 0), 0.0);
        fx.resize(m);

        for (int i = 0; i < p; i++) {
          thetaF(i, 0) = fv(thetaIn(i, 0), 1.0);  // seed direction i
          evalADInplace<fv>(thetaF, fullTheta, g, yp, ret, J, AlastA);
          if (i == 0) {
            for (int k = 0; k < m; k++) fx(k, 0) = ret(k, 0).val();
          }
          for (int k = 0; k < m; k++) Js(k, i) = ret(k, 0).d();
          thetaF(i, 0) = fv(thetaIn(i, 0), 0.0);  // reset tangent for next seed
        }
        for (int i = 0; i < m; i++) Asave_[i] = fx(i, 0);
      }

      // ---- Second-order (Hessian) sensitivities, rxode2lincmt#17 ----------
      //
      // One step evaluated on a second-order jet (value, gradient, Hessian in
      // one pass, linCmtJet.h) over the FULL theta (p1, v1, ..., ka).  On an ordinary step the
      // carried state is rebuilt as a function of theta from the saved
      // amounts A, their Jacobian J (A_, restoreJacTo layout) and their
      // Hessians Hlast:
      //
      //   Alast_i(theta) = A_i + J_i d + 1/2 d' H_i d,   d = theta - theta0
      //
      // The first-order path (getAlastAD) carries only A + J d: exact for the
      // gradient, zero curvature, so a second-order evaluation of it is wrong from
      // the second dose on.  quadCarry = false reproduces it (tests only).
      // Steady-state steps are closed form in theta and use no carry.

      // Central volume as a function of theta (templated getVc()).
      template <typename T>
      T getVcT(const Eigen::Matrix<T, Eigen::Dynamic, 1>& theta) const {
        switch (ncmt_*100 + trans_) {
        case 311: return 1.0/(1.0/theta(1) + theta(3) + theta(5));
        case 211: return 1.0/(1.0/theta(1) + theta(3));
        case 310: return 1.0/(theta(1) + theta(3) + theta(5));
        case 210: return 1.0/(theta(1) + theta(3));
        case 110: return 1.0/theta(1);
        default:  return theta(1);
        }
      }

      // true when the context built for another key must be rebuilt
      template <typename T>
      bool ctxStale(ThetaCtx<T>& cx) const {
        if (cx.ok && cx.key == ctxKey_) return false;
        cx.key = ctxKey_;
        cx.ok = true;
        return true;
      }

      void ctxKeyBegin() {
        ctxKey_.clear();
        ctxKey_.push_back(off_*10000 + ncmt_*1000 + oral0_*100 + trans_);
        ctxKey_.push_back(numDiff_);
      }

      // The Hessian pass's context: theta as a jet over the q seeded
      // directions idx, its micro constants and disposition.
      template <int NM>
      void hessCtxBuild(const Eigen::Matrix<double, Eigen::Dynamic, 1>& theta0,
                        const int *idx, int q) {
        typedef stan::math::jet2<NM> jet2t;
        const int n = ncmt_*2 + oral0_;
        ThetaCtx<jet2t>& cx = hessCtx<NM>();
        cx.pc.clear();
        cx.th.resize(n);
        for (int i = 0; i < n; i++) cx.th(i) = jet2t(theta0(i));
        for (int a = 0; a < q; a++) cx.th(idx[a]).g_[a] = 1.0;
        Eigen::Matrix<jet2t, Eigen::Dynamic, 2> g = stan::math::macros2micros(cx.th, ncmt_, trans_);
        jet2t ka = 0.0;
        if (oral0_) ka = cx.th(ncmt_*2);
        linCmtDisp<jet2t>(g, ka, cx.dp);
        cx.vc = getVcT<jet2t>(cx.th);
      }

      // The multi-direction pass's context: the full theta seeded on the p
      // requested directions and the kernel's disposition.
      template <int N>
      void dualCtxBuild(const Eigen::Matrix<double, Eigen::Dynamic, 1>& thetaIn, int p) {
        typedef stan::math::dualN<N> dv;
        ThetaCtx<dv>& cx = dualCtx<N>();
        cx.pc.clear();
        Eigen::Matrix<dv, Eigen::Dynamic, 1> thetaF(p);
        for (int j = 0; j < p; j++) thetaF(j, 0) = dv::seed(thetaIn(j, 0), j);
        cx.th.resize(ncmt_*2 + oral0_);
        trueThetaInplace<dv>(thetaF, cx.th);
        Eigen::Matrix<dv, Eigen::Dynamic, 2> g(ncmt_, 2);
        stan::math::macros2microsInplace(cx.th, ncmt_, trans_, g);
        dv ka = 0.0;
        if (oral0_) ka = cx.th[ncmt_*2];
        linCmtDisp<dv>(g, ka, cx.dp);
      }

      // Carried amounts of the one second-order pass of linCmtFwdHess: the jet
      // over the q differentiated directions idx carries A + J d + 1/2 d' H d
      // as value A, gradient J(i, idx) and Hessian (H_kl + H_lk) / 2.
      template <int NM>
      void hessCarryYp(const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>& J,
                       const double *Hlast, bool quadCarry, const int *idx, int q,
                       Eigen::Matrix<stan::math::jet2<NM>, Eigen::Dynamic, 1>& yp) const {
        typedef stan::math::jet2<NM> jet2t;
        int m = ncmt_ + oral0_;
        int n = ncmt_*2 + oral0_;
        yp.resize(m);
        for (int i = 0; i < m; i++) {
          jet2t y(A_[i]);
          for (int a = 0; a < q; a++) {
            y.g_[a] = J(i, idx[a]);
            if (!quadCarry || Hlast == NULL) continue;
            const double *Hi = Hlast + (size_t)i*n*n;
            for (int b = a; b < q; b++)
              y.h_[jet2t::at(a, b)] = 0.5*(Hi[idx[a] + idx[b]*n] + Hi[idx[b] + idx[a]*n]);
          }
          yp(i) = y;
        }
      }

      // ---- eta-space second-order step (time-varying parameters) ----------
      //
      // One step on a second-order jet over random-effect directions, where
      // each slot's parameter is this row's own quadratic in eta,
      //
      //   p_k(eta) = p_k + G_k . d + 1/2 d' GG_k d,
      //
      // and the prior amounts are the carried quadratic
      //
      //   A_i(eta) = A_i + S1_i . d + 1/2 d' S2_i d.
      //
      // Because the expansion is in eta, not in the PK parameters, it is exact
      // when the parameters change between records (a time-varying covariate):
      // each row brings its own p(eta).  nE directions, eMax the storage
      // stride; G is 7 x eMax (slot-major), GG 7 x eMax x eMax, S1 m x eMax,
      // S2 m x eMax x eMax.  Outputs the amounts Aout and the new S1/S2.
      // A jet pass covers at most RX_LINCMT_DUAL_MAX directions: more than that
      // are split into chunks, and each pass takes the directions of two
      // chunks (all of them when nE fits).
      void linCmtEtaStep(const Eigen::Matrix<double, Eigen::Dynamic, 1>& p0,
                         const double *A, int nE, int eMax,
                         const double *G, const double *GG,
                         const double *S1, const double *S2,
                         double *Aout, double *S1out, double *S2out, int order = 2) const {
        etaChunks(nE, order, [&](auto nm, auto ord, const int *dirs, int w) {
          typedef stan::math::jet<decltype(nm)::value, decltype(ord)::value> jet2t;
          etaPass<jet2t>(p0, dirs, w, eMax, G, GG, Aout, S1out, S2out,
                         [&](const lck::Disp<jet2t>& dp, Eigen::Matrix<jet2t, Eigen::Dynamic, 1>& ret) {
            Eigen::Matrix<jet2t, Eigen::Dynamic, 1> yp(ret.size());
            for (int i = 0; i < yp.size(); i++)
              etaJet(A[i], S1 + (size_t)i*eMax, S2 + (size_t)i*eMax*eMax, dirs, w, eMax, yp(i));
            linCmtStep<jet2t>(dp, yp, ret);
          });
        });
      }

      // One kernel call of a steady-state record as linCmtB() solved it: the
      // closed form (type linCmtSsInf8/SsInf/SsBolus, with var the infusion
      // duration or bolus amount and tau), or an advance over dt (type
      // linCmtNormal), from the parameters th with the 1 + oral0 rates in force.
      struct etaSsStage {
        int type, off;       // off: off_ of the call
        double var, tau, from, dt;  // from: where dt starts on the solve's clock
        double rate[2];
        double th[7];
        bool dose;           // it starts with the steady state's bolus (etaSs)
      };
      // A steady state: the calls seq (an infusion's closed form and what followed it), with a cycle from the periodic
      // state of that on; its bolus is amt into cmt (-1: none).
      struct etaSs {
        std::vector<etaSsStage> cycle, seq, lead;  // lead: before the cycles that are made (reps)
        int cmt = -1;
        double amt = 0.0;
        int reps = 0;  // > 0: not the periodic state but the amounts that many cycles end in, from nothing or
        // from the amounts A0 with the derivatives S0 and H0 (linCmtEtaStep's S1, S2)
        const double *A0 = NULL, *S0 = NULL, *H0 = NULL;
      };

      // the calls s from the amounts ret on, with the bolus d into cmt (-1: none)
      template <typename J>
      void etaStages(const lck::Disp<J>& dp, const std::vector<etaSsStage>& s, int cmt, const J& d,
                     Eigen::Matrix<J, Eigen::Dynamic, 1>& ret) {
        for (const etaSsStage& st : s) {
          double rate[2] = {st.rate[0], st.rate[1]};
          rate_ = rate;
          dt_ = st.dt;
          setSsInf(st.var, st.tau);
          type_ = st.type;
          if (st.dose && cmt >= 0) ret(cmt) += d;
          const Eigen::Matrix<J, Eigen::Dynamic, 1> yp = ret;
          linCmtKernel<J>(dp, yp, ret);
        }
      }

      // The periodic state x = cycle(x) with the bolus d.  The cycle is affine in x, so each correction by the inverse
      // of its double part is right one derivative further: three give the value, gradient and Hessian.
      template <typename J>
      void etaPeriodic(const lck::Disp<J>& dp, const etaSs& ss, const J& d, Eigen::Matrix<J, Eigen::Dynamic, 1>& x) {
        const int m = (int)x.size();
        Eigen::Matrix<J, Eigen::Dynamic, 1> y(m);
        const auto turn = [&](const Eigen::Matrix<J, Eigen::Dynamic, 1>& from) {
          y = from;
          etaStages<J>(dp, ss.cycle, ss.cmt, d, y);
        };
        Eigen::MatrixXd P(m, m);
        for (int i = 0; i < m; i++) x(i) = J(0.0);
        turn(x);
        const Eigen::Matrix<J, Eigen::Dynamic, 1> y0 = y;
        for (int c = 0; c < m; c++) {
          x(c) = J(1.0);
          turn(x);
          x(c) = J(0.0);
          for (int i = 0; i < m; i++) P(i, c) = (i == c) - (y(i) - y0(i)).v_;
        }
        // a compartment nothing leaves or enters (q = 0) stays as it is
        for (int c = 0; c < m; c++) if (P.row(c).cwiseAbs().maxCoeff() == 0.0) P(c, c) = 1.0;
        P = P.inverse().eval();
        for (int k = 0; k < 3; k++) {
          turn(x);
          const Eigen::Matrix<J, Eigen::Dynamic, 1> x0 = x;
          for (int i = 0; i < m; i++) for (int j = 0; j < m; j++) x(i) += P(i, j) * (y(j) - x0(j));
        }
      }

      // The eta-space step of a steady-state record with p(eta)
      // (linCmtEtaStep's G, GG).  No prior amounts enter.  R1/R2 (NULL for none)
      // are the eta gradient and Hessian of the dose's amount relative to the
      // solved one (a modeled bioavailability).  With central off only the depot
      // fills.  Leaves the kernel set up for a normal step.
      void linCmtEtaSsStep(const Eigen::Matrix<double, Eigen::Dynamic, 1>& p0,
                           int nE, int eMax, const double *G, const double *GG,
                           const etaSs& ss, const double *R1, const double *R2,
                           double *Aout, double *S1out, double *S2out, int order = 2) {
        off_ = 0;
        etaChunks(nE, order, [&](auto nm, auto ord, const int *dirs, int w) {
          typedef stan::math::jet<decltype(nm)::value, decltype(ord)::value> jet2t;
          etaPass<jet2t>(p0, dirs, w, eMax, G, GG, Aout, S1out, S2out,
                         [&](const lck::Disp<jet2t>& dp, Eigen::Matrix<jet2t, Eigen::Dynamic, 1>& ret) {
            jet2t d = 1.0;
            if (R1 != NULL) etaJet(1.0, R1, R2, dirs, w, eMax, d);
            d = d * ss.amt;
            if (ss.reps > 0) {
              for (int i = 0; i < ret.size(); i++) {
                if (ss.A0 == NULL) ret(i) = jet2t(0.0);
                else etaJet(ss.A0[i], ss.S0 + (size_t)i*eMax, ss.H0 + (size_t)i*eMax*eMax, dirs, w, eMax, ret(i));
              }
              etaStages<jet2t>(dp, ss.lead, ss.cmt, d, ret);
              for (int k = 0; k < ss.reps; k++) etaStages<jet2t>(dp, ss.cycle, ss.cmt, d, ret);
            } else if (!ss.cycle.empty()) {
              etaPeriodic<jet2t>(dp, ss, d, ret);
            }
            etaStages<jet2t>(dp, ss.seq, ss.cmt, d, ret);
            const bool depot = (ss.cycle.empty() ? ss.seq : ss.cycle)[0].off == lck::OFF_SS;
            for (int i = oral0_; depot && i < ret.size(); i++) ret(i) = jet2t(0.0);
          });
        });
        type_ = linCmtNormal;
        rate_ = NULL;
      }

      // d/deta and d2/deta2 of a row's concentration Ac/Vc from its carried
      // amounts after the step, before the row's dose.  p0, G and GG are the row's
      // own parameters and local model: under locf the step ran with the
      // previous row's, but the concentration divides by the row's own volume.
      void linCmtEtaConc(const Eigen::Matrix<double, Eigen::Dynamic, 1>& p0,
                         double Ac, int nE, int eMax,
                         const double *G, const double *GG,
                         const double *S1, const double *S2,
                         double *C1, double *C2, int order = 2) const {
        const size_t c = oral0_;
        etaChunks(nE, order, [&](auto nm, auto ord, const int *dirs, int w) {
          typedef stan::math::jet<decltype(nm)::value, decltype(ord)::value> jet2t;
          Eigen::Matrix<jet2t, Eigen::Dynamic, 1> th(p0.size());
          etaTheta(p0, G, GG, dirs, w, eMax, th);
          jet2t y;
          etaJet(Ac, S1 + c*eMax, S2 + c*eMax*eMax, dirs, w, eMax, y);
          jet2t cp = y / getVcT<jet2t>(th);
          etaOut(cp, dirs, w, eMax, C1, C2);
        });
      }

      // pass(integral_constant NM, integral_constant order, dirs, w) over the chunks of nE directions (see
      // linCmtEtaStep).  order 1: the first-order jet over the directions, no pairs of chunks; S2, C2 and GG are
      // neither read nor written.  The caller declares it by the model's layout (which1 = -29), never per call.
      template <typename Pass>
      static void etaChunks(int nE, int order, Pass pass) {
        const int cs = (nE <= RX_LINCMT_DUAL_MAX || order == 1) ? std::min(nE, RX_LINCMT_DUAL_MAX)
                                                                 : RX_LINCMT_DUAL_MAX / 2;
        int dirs[RX_LINCMT_DUAL_MAX];
        for (int c0 = 0; c0 < nE; c0 += cs) {
          for (int c1 = c0; c1 < nE; c1 += cs) {
            int w = 0;
            for (int d = c0; d < std::min(nE, c0 + cs); d++) dirs[w++] = d;
            if (c1 != c0 && order > 1) for (int d = c1; d < std::min(nE, c1 + cs); d++) dirs[w++] = d;
            if (order == 1) etaWidth<1>(pass, dirs, w);
            else etaWidth<2>(pass, dirs, w);
            if (order == 1) break;
          }
        }
      }

      template <int ORD, typename Pass>
      static void etaWidth(Pass& pass, const int *dirs, int w) {
        const std::integral_constant<int, ORD> ord{};
        if (w <= 3) pass(std::integral_constant<int, 3>(), ord, dirs, w);
        else if (w <= 5) pass(std::integral_constant<int, 5>(), ord, dirs, w);
        else pass(std::integral_constant<int, 7>(), ord, dirs, w);
      }

      // x = x0 + G.d + 1/2 d'GG d over the directions dirs as a jet: gradient
      // G, Hessian (GG_ab + GG_ba) / 2 (stride eMax, row base).
      template <int NM, int ORD>
      void etaJet(double x0, const double *Gr, const double *GGr, const int *dirs,
                  int w, int eMax, stan::math::jet<NM, ORD>& x) const {
        typedef stan::math::jet<NM, ORD> jet2t;
        x = jet2t(x0);
        for (int a = 0; a < w; a++) {
          x.g_[a] = Gr[dirs[a]];
          if constexpr (ORD > 1) {
            for (int b = a; b < w; b++)
              x.h_[jet2t::at(a, b)] = 0.5*(GGr[dirs[a]*eMax + dirs[b]] + GGr[dirs[b]*eMax + dirs[a]]);
          }
        }
      }

      // the row's parameters as jets (etaJet per slot)
      template <typename J>
      void etaTheta(const Eigen::Matrix<double, Eigen::Dynamic, 1>& p0,
                    const double *G, const double *GG, const int *dirs, int w, int eMax,
                    Eigen::Matrix<J, Eigen::Dynamic, 1>& th) const {
        for (int k = 0; k < th.size(); k++)
          etaJet(p0(k), G + (size_t)k*eMax, GG + (size_t)k*eMax*eMax, dirs, w, eMax, th(k));
      }

      // a jet's gradient and Hessian into the eta-space blocks (stride eMax)
      template <int NM, int ORD>
      static void etaOut(const stan::math::jet<NM, ORD>& x, const int *dirs, int w, int eMax, double *o1, double *o2) {
        for (int a = 0; a < w; a++) {
          o1[dirs[a]] = x.g_[a];
          if constexpr (ORD > 1) for (int b = a; b < w; b++)
            o2[dirs[a]*eMax + dirs[b]] = o2[dirs[b]*eMax + dirs[a]] = x.h_[stan::math::jet<NM, ORD>::at(a, b)];
        }
      }

      // One pass of an eta-space step: body(dp, ret) fills the amounts from the
      // disposition of the row's p(eta).
      template <typename J, typename Body>
      void etaPass(const Eigen::Matrix<double, Eigen::Dynamic, 1>& p0,
                   const int *dirs, int w, int eMax, const double *G, const double *GG,
                   double *Aout, double *S1out, double *S2out, Body body) const {
        const int m = ncmt_ + oral0_;
        Eigen::Matrix<J, Eigen::Dynamic, 1> th(ncmt_*2 + oral0_), ret(m);
        etaTheta(p0, G, GG, dirs, w, eMax, th);
        Eigen::Matrix<J, Eigen::Dynamic, 2> g = stan::math::macros2micros(th, ncmt_, trans_);
        J ka = 0.0;
        if (oral0_) ka = th(ncmt_*2);
        lck::Disp<J> dp;
        linCmtDisp<J>(g, ka, dp);
        body(dp, ret);
        for (int i = 0; i < m; i++) {
          Aout[i] = ret(i).v_;
          etaOut(ret(i), dirs, w, eMax, S1out + (size_t)i*eMax, S2out + (size_t)i*eMax*eMax);
        }
      }

      // Full-theta indices differentiated under the ndiff mask (0 = all).
      int hessIndices(int *idxOut) const {
        int nd = effDiff();
        static const int bits[6] = {diffP1, diffV1, diffP2, diffP3, diffP4, diffP5};
        int c = 0;
        for (int j = 0; j < 2*ncmt_; j++) {
          if ((nd & bits[j]) != 0) idxOut[c++] = j;
        }
        if (oral0_ && (nd & diffKa) != 0) idxOut[c++] = 2*ncmt_;
        return c;
      }

      // Value, Jacobian and Hessian of the amounts after one step, plus the
      // Hessian of the central concentration.  theta0 is the full theta;
      // Hlast/Hout hold m column-major n x n blocks (block i = amount i);
      // HcOut is n x n.  Only the ndiff-masked entries are differentiated
      // (one jet pass over the q of them); the rest are 0, matching the
      // zero Jacobian columns updateJfromJs() leaves.  Writes nothing into
      // Asave_.
      void linCmtFwdHess(const Eigen::Matrix<double, Eigen::Dynamic, 1>& theta0,
                         const double *Hlast, bool quadCarry,
                         Eigen::Matrix<double, Eigen::Dynamic, 1>& fx,
                         Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>& Jout,
                         double *Hout, double *HcOut) {
        int idx[7];
        const int q = hessIndices(idx);
        if (q <= 3) hessPass<3>(theta0, Hlast, quadCarry, idx, q, fx, Jout, Hout, HcOut);
        else if (q <= 5) hessPass<5>(theta0, Hlast, quadCarry, idx, q, fx, Jout, Hout, HcOut);
        else hessPass<7>(theta0, Hlast, quadCarry, idx, q, fx, Jout, Hout, HcOut);
      }

      template <int NM>
      void hessPass(const Eigen::Matrix<double, Eigen::Dynamic, 1>& theta0,
                    const double *Hlast, bool quadCarry, const int *idx, int q,
                    Eigen::Matrix<double, Eigen::Dynamic, 1>& fx,
                    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>& Jout,
                    double *Hout, double *HcOut) {
        typedef stan::math::jet2<NM> jet2t;
        int m = ncmt_ + oral0_;
        int n = ncmt_*2 + oral0_;
        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> J;
        restoreJacTo(&A_[0], J);
        ThetaCtx<jet2t>& cx = hessCtx<NM>();
        Eigen::Matrix<jet2t, Eigen::Dynamic, 1>& ret = cx.ret;
        Eigen::Matrix<jet2t, Eigen::Dynamic, 1>& ypf = cx.yp;
        ret.resize(m);
        ypf.resize(m);
        fx.resize(m);
        Jout = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>::Zero(m, n);
        std::fill(Hout, Hout + (size_t)m*n*n, 0.0);
        if (HcOut != NULL) std::fill(HcOut, HcOut + (size_t)n*n, 0.0);
        ctxKeyBegin();
        ctxKey_.push_back(q);
        for (int a = 0; a < q; a++) ctxKey_.push_back(idx[a]);
        for (int i = 0; i < n; i++) ctxKey_.push_back(theta0(i));
        if (ctxStale(cx)) hessCtxBuild<NM>(theta0, idx, q);
        hessCarryYp<NM>(J, Hlast, quadCarry, idx, q, ypf);
        linCmtKernel<jet2t>(cx.dp, ypf, ret, &cx.pc);
        for (int c = 0; c < m; c++) fx(c) = ret(c).v_;
        jet2t cp;
        if (HcOut != NULL) cp = ret(oral0_) / cx.vc;
        for (int a = 0; a < q; a++) {
          for (int b = a; b < q; b++) {
            const int k = idx[a], l = idx[b], at = jet2t::at(a, b);
            for (int c = 0; c < m; c++) {
              Hout[(size_t)c*n*n + k + l*n] = ret(c).h_[at];
              Hout[(size_t)c*n*n + l + k*n] = ret(c).h_[at];
            }
            if (HcOut != NULL) HcOut[k + l*n] = HcOut[l + k*n] = cp.h_[at];
          }
          for (int c = 0; c < m; c++) Jout(c, idx[a]) = ret(c).g_[a];
        }
      }

      // Multi-directional forward-mode Jacobian: ONE pass through the same
      // templated kernels with a dualN scalar, so the primal -- every exp(),
      // division and eigen-decomposition -- is computed once and all the
      // requested directions ride through it, where linCmtFwdJac repeats the
      // whole evaluation once per direction with one tangent each.  Unlike
      // linCmtSeqTailJac this is not restricted to ordinary rows: the
      // steady-state kernels get the same sharing.  Results are bitwise
      // identical to linCmtFwdJac -- dualN reproduces the operation order of
      // each stan/math/fwd rule it replaces, and carries fvar's Eigen cost
      // traits so the small matrix products unroll the same way.
      //
      // This instantiates ONE dual width, the widest a linCmt() model can
      // ask for (2*ncmt + oral0 <= 7), where the row tail below instantiates
      // each requested count separately.  The chain reached from here drags
      // in macros2micros, the eigen-decomposition and all nine steady-state
      // kernels, and seven copies of that dominated both the object size and
      // the compile time of this translation unit.  Unused tangent slots
      // stay zero and every dualN rule is elementwise in the tangent, so the
      // live slots are bit for bit what a narrower width gives; the cost is
      // some wasted arithmetic on the rows that do not reach the tail
      // (steady state, and shapes the window cannot factor), a small
      // minority of a solve.
      void linCmtDualJac(const Eigen::Matrix<double, Eigen::Dynamic, 1>& thetaIn,
                         Eigen::Matrix<double, Eigen::Dynamic, 1>& fx,
                         Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>& Js) {
        const int p = (int)thetaIn.size();
        if (p < 1 || p > RX_LINCMT_DUAL_MAX) linCmtFwdJac(thetaIn, fx, Js);
        else if (p <= 3) dualPass<3>(thetaIn, p, fx, Js);
        else if (p <= 5) dualPass<5>(thetaIn, p, fx, Js);
        else dualPass<7>(thetaIn, p, fx, Js);
      }

      // The carried amounts as a jet over the seeded directions: value A, gradient
      // sum_k J(i, k) dtheta_k (theta's own gradient) -- the amounts' first-order
      // expansion in theta, with no theta-free part to rebuild.
      template <int N>
      void dualCarryYp(ThetaCtx<stan::math::dualN<N> >& cx) {
        const int m = ncmt_ + oral0_;
        int kk[7], nk = 0;
        kk[nk++] = 0;
        kk[nk++] = 1;
        if (ncmt_ >= 2) { kk[nk++] = 2; kk[nk++] = 3; }
        if (ncmt_ == 3) { kk[nk++] = 4; kk[nk++] = 5; }
        if (oral0_) kk[nk++] = 2*ncmt_;
        // Jacobian rows as saveJac() lays them out after the amounts (the depot
        // row only depends on ka)
        const int w = 2*ncmt_ + oral0_;
        const double *Jr = &A_[m];
        typedef stan::math::dualN<N> dv;
        for (int i = 0; i < m; i++) {
          dv y(A_[i]);
          for (int c = 0; c < nk; c++) {
            const int k = kk[c];
            const double jv = i >= oral0_ ? Jr[w*(i - oral0_) + k] : (k == 2*ncmt_ ? Jr[w*ncmt_] : 0.0);
            const stan::math::jv2 s = stan::math::jsplat(jv);
            for (int l = 0; l < dv::NP / 2; l++) stan::math::jvp(y.g_)[l] += s * stan::math::jvp(cx.th(k).g_)[l];
          }
          cx.yp(i) = y;
        }
      }

      template <int N>
      void dualPass(const Eigen::Matrix<double, Eigen::Dynamic, 1>& thetaIn, int p,
                    Eigen::Matrix<double, Eigen::Dynamic, 1>& fx,
                    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>& Js) {
        typedef stan::math::dualN<N> dv;
        const int m = ncmt_ + oral0_;
        ThetaCtx<dv>& cx = dualCtx<N>();
        cx.yp.resize(m);
        cx.ret.resize(m);
        fx.resize(m);
        ctxKeyBegin();
        ctxKey_.push_back(p);
        ctxKey_.append(thetaIn.data(), p);
        ctxKey_.append(trueTheta_.data(), (int)trueTheta_.size());
        if (ctxStale(cx)) dualCtxBuild<N>(thetaIn, p);
        if (type_ == linCmtNormal) dualCarryYp<N>(cx);
        linCmtKernel<dv>(cx.dp, cx.yp, cx.ret, &cx.pc);
        saveAlast<dv>(cx.ret);
        for (int k = 0; k < m; k++) {
          fx(k, 0) = cx.ret(k, 0).v_;
          for (int j = 0; j < p; j++) Js(k, j) = cx.ret(k, 0).g_[j];
        }
        for (int i = 0; i < m; i++) Asave_[i] = fx(i, 0);
      }

      // The dual pass without directions: the same kernel with the scalar double, its own context.  The saved
      // Jacobian is zero.
      void valuePass(const Eigen::Matrix<double, Eigen::Dynamic, 1>& thetaIn,
                     Eigen::Matrix<double, Eigen::Dynamic, 1>& fx) {
        const int m = ncmt_ + oral0_;
        ThetaCtx<double>& cx = valueCtx_;
        cx.yp.resize(m);
        cx.ret.resize(m);
        fx.resize(m);
        ctxKeyBegin();
        ctxKey_.append(thetaIn.data(), (int)thetaIn.size());
        ctxKey_.append(trueTheta_.data(), (int)trueTheta_.size());
        if (ctxStale(cx)) {
          cx.pc.clear();
          cx.th.resize(ncmt_*2 + oral0_);
          trueThetaInplace<double>(thetaIn, cx.th);
          Eigen::Matrix<double, Eigen::Dynamic, 2> g(ncmt_, 2);
          stan::math::macros2microsInplace(cx.th, ncmt_, trans_, g);
          linCmtDisp<double>(g, oral0_ ? cx.th[ncmt_*2] : 0.0, cx.dp);
        }
        for (int i = 0; i < m; i++) cx.yp(i) = A_[i];
        linCmtKernel<double>(cx.dp, cx.yp, cx.ret, &cx.pc);
        for (int i = 0; i < m; i++) Asave_[i] = fx(i) = cx.ret(i);
        std::fill(Asave_ + m, Asave_ + m + ncmt_*(2*ncmt_ + oral0_) + oral0_, 0.0);
      }

      Eigen::Matrix<double, Eigen::Dynamic, 1>
      fdouble(const Eigen::Matrix<double, Eigen::Dynamic, 1>& theta,
              const Eigen::Matrix<double, Eigen::Dynamic, 2>& g,
              const Eigen::Matrix<double, Eigen::Dynamic, 1>& yp) {
        Eigen::Matrix<double, Eigen::Dynamic, 1> ret0(ncmt_ + oral0_, 1);
        fdoubleTo(theta, g, yp, ret0);
        return ret0;
      }

      // fdouble() into a caller-owned vector (no allocation once sized).
      void fdoubleTo(const Eigen::Matrix<double, Eigen::Dynamic, 1>& theta,
                     const Eigen::Matrix<double, Eigen::Dynamic, 2>& g,
                     const Eigen::Matrix<double, Eigen::Dynamic, 1>& yp,
                     Eigen::Matrix<double, Eigen::Dynamic, 1>& ret0) {
        double ka = 0.0;
        if (oral0_) {
          ka = theta[ncmt_*2];
        }
        ret0.resize(ncmt_ + oral0_);
        linCmtKernel<double>(g, yp, ka, ret0);
      }

      // operator()(theta) into a caller-owned vector: the value-path row
      // without the return-value allocation.
      void evalTo(const Eigen::Matrix<double, Eigen::Dynamic, 1>& theta,
                  Eigen::Matrix<double, Eigen::Dynamic, 1>& fx) {
        // g_ and ka follow from theta: rows at the same theta share the disposition
        // and the coefficients of a repeated time step
        ctxKeyBegin();
        ctxKey_.append(theta.data(), (int)theta.size());
        if (ctxStale(valCtx_)) {
          valCtx_.pc.clear();
          linCmtDisp<double>(g_, oral0_ ? theta[ncmt_*2] : 0.0, valCtx_.dp);
        }
        fx.resize(ncmt_ + oral0_);
        linCmtKernel<double>(valCtx_.dp, yp_, fx, &valCtx_.pc);
        for (int i = 0; i < ncmt_ + oral0_; i++) {
          Asave_[i] = fx(i, 0);
        }
      }

      Eigen::Matrix<double, Eigen::Dynamic, 1> operator()(const Eigen::Matrix<double, Eigen::Dynamic, 1>& theta) {
        Eigen::Matrix<double, Eigen::Dynamic, 1> ret0 = fdouble(theta, g_, yp_);
        for (int i = 0; i < ncmt_ + oral0_; i++) {
          Asave_[i] = ret0(i, 0);
        }
        return ret0;
      }

      // Senstivity function value
      //
      // @param thetaIn the input parameters
      //
      // @return the compartment values
      //
      Eigen::Matrix<double, Eigen::Dynamic, 1> fdoubles(const Eigen::Matrix<double, Eigen::Dynamic, 1>& thetaIn) {
        Eigen::Matrix<double, Eigen::Dynamic, 1> theta = trueTheta(thetaIn);
        Eigen::Matrix<double, Eigen::Dynamic, 2> g = stan::math::macros2micros(theta, ncmt_, trans_);
        Eigen::Matrix<double, Eigen::Dynamic, 1> yp = getAlast(theta);
        return fdouble(theta, g, yp);
      }

      void calcFx(Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1>> thetaIn) {
        fx_ = fdoubles(thetaIn);
        for (int i = 0; i < ncmt_ + oral0_; i++) {
          Asave_[i] = fx_(i, 0);
        }
        fxIsZero_ = fx_.isZero();
      }
      void calcFx(Eigen::Matrix<double, Eigen::Dynamic, 1>& thetaIn0) {
        Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1>> thetaIn(thetaIn0.data(),
                                                                     thetaIn0.size());
        calcFx(thetaIn);
      }

      void fCentralJac(const Eigen::Matrix<double, Eigen::Dynamic, 1>& thetaIn,
                       double *h,
                       Eigen::Matrix<double, Eigen::Dynamic, 1>& fx,
                       Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>& Js) {
        Eigen::Matrix<double, Eigen::Dynamic, 1> fup;
        Eigen::Matrix<double, Eigen::Dynamic, 1> fdown;
        Eigen::Matrix<double , Eigen::Dynamic, 1> thetaCur;
        fx = fx_;
        if (fxIsZero_) {
          Js.setZero();
          return;
        }
        double hhh;
        for (int i = 0; i < thetaIn.size(); i++) {
          if (i == sensV1_ && !amtDepV1()) {
            Js.col(i) = Eigen::Matrix<double, Eigen::Dynamic, 1>::Zero(Js.rows());
          } else {
            thetaCur = thetaIn;
            hhh = h[i]*thetaIn[i] + h[i];
            thetaCur(i, 0) += hhh;
            fup = fdoubles(thetaCur);
            thetaCur(i, 0) -= 2*hhh;
            fdown = fdoubles(thetaCur);
            Js.col(i) = (fup - fdown).array()/(2*hhh)*scaleC_(i);
          }
        }
        fx = fdoubles(thetaIn);
        for (int i = 0; i < ncmt_ + oral0_; i++) {
          Asave_[i] = fx(i, 0);
        }
      }

      void fF3Jac(const Eigen::Matrix<double, Eigen::Dynamic, 1>& thetaIn,
                         double *h,
                         Eigen::Matrix<double, Eigen::Dynamic, 1>& fx,
                         Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>& Js) {
        Eigen::Matrix<double, Eigen::Dynamic, 1> fh;
        Eigen::Matrix<double, Eigen::Dynamic, 1> f2h;
        Eigen::Matrix<double , Eigen::Dynamic, 1> thetaCur;
        fx = fx_;
        if (fxIsZero_) {
          Js.setZero();
          return;
        }
        double hhh;
        for (int i = 0; i < thetaIn.size(); i++) {
          if (i == sensV1_ && !amtDepV1()) {
            Js.col(i) = Eigen::Matrix<double, Eigen::Dynamic, 1>::Zero(Js.rows());
          } else {
            thetaCur = thetaIn;
            hhh = h[i]*thetaIn[i] + h[i];
            thetaCur(i, 0) += hhh;
            fh = fdoubles(thetaCur);
            thetaCur(i, 0) += hhh;
            f2h = fdoubles(thetaCur);
            Js.col(i) = (-3.0*fx + 4.0*fh - f2h).array()/(2*hhh)*scaleC_(i, 0);
          }
        }
      }

      void fEndpoint5Jac(const Eigen::Matrix<double, Eigen::Dynamic, 1>& thetaIn,
                         double *h,
                         Eigen::Matrix<double, Eigen::Dynamic, 1>& fx,
                         Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>& Js) {
        Eigen::Matrix<double, Eigen::Dynamic, 1> fh;
        Eigen::Matrix<double, Eigen::Dynamic, 1> f2h;
        Eigen::Matrix<double, Eigen::Dynamic, 1> f3h;
        Eigen::Matrix<double, Eigen::Dynamic, 1> f4h;
        Eigen::Matrix<double , Eigen::Dynamic, 1> thetaCur;
        fx = fx_;
        if (fxIsZero_) {
          Js.setZero();
          return;
        }
        double hhh;
        for (int i = 0; i < thetaIn.size(); i++) {
          if (i == sensV1_ && !amtDepV1()) {
            Js.col(i) = Eigen::Matrix<double, Eigen::Dynamic, 1>::Zero(Js.rows());
          } else {
            thetaCur = thetaIn;
            hhh = h[i]*thetaIn[i] + h[i];
            thetaCur(i, 0) += hhh;
            fh = fdoubles(thetaCur);
            thetaCur(i, 0) += hhh;
            f2h = fdoubles(thetaCur);
            thetaCur(i, 0) += hhh;
            f3h = fdoubles(thetaCur);
            thetaCur(i, 0) += hhh;
            f4h = fdoubles(thetaCur);
            Js.col(i) = (-25.0*fx + 48.0*fh -
                         36.0*f2h + 16.0*f3h -
                         3*f4h).array()/(12.0*hhh)*scaleC_(i, 0);
          }
        }
      }

      bool anySuspect(Eigen::Matrix<double, Eigen::Dynamic, 1>& fx) {
        for (int i = oral0_; i < fx.size(); i++) {
          double afx = std::abs(fx(i, 0));
          if (afx <= suspect_) {
            return true;
          }
        }
        return false;
      }

      void fHCalcJac(const Eigen::Matrix<double, Eigen::Dynamic, 1>& thetaIn,
                     double *h,
                     Eigen::Matrix<double, Eigen::Dynamic, 1>& fx,
                     Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>& Js) {
        fx = fx_;
        Js.setZero();
      }

      void fForwardJac(const Eigen::Matrix<double, Eigen::Dynamic, 1>& thetaIn,
                       double *h,
                       Eigen::Matrix<double, Eigen::Dynamic, 1>& fx,
                       Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>& Js) {
        Eigen::Matrix<double, Eigen::Dynamic, 1> fup;
        Eigen::Matrix<double, Eigen::Dynamic, 1> fnext;
        Eigen::Matrix<double, Eigen::Dynamic, 1> fnext2;
        Eigen::Matrix<double, Eigen::Dynamic, 1> fcur;
        Eigen::Matrix<double , Eigen::Dynamic, 1> thetaCur;
        fx = fx_;
        if (fxIsZero_) {
          Js.setZero();
          return;
        }
        double hhh;
        for (int i = 0; i < thetaIn.size(); i++) {
          if (i == sensV1_ && !amtDepV1()) {
            Js.col(i) = Eigen::Matrix<double, Eigen::Dynamic, 1>::Zero(Js.rows());
          } else {
            thetaCur = thetaIn;
            hhh = h[i];
            thetaCur(i, 0) += hhh;
            fup = fdoubles(thetaCur);
            fcur = (fup - fx).array()/(hhh)*scaleC_(i, 0);
            if (forwardMax_ >= 2 &&
                anySuspect(fcur)) {
              thetaCur(i, 0) += hhh;
              fnext           = fdoubles(thetaCur);
              fcur = (-3.0*fx + 4.0*fup - fnext).array()/(2.0*hhh)*scaleC_(i, 0);
              if (forwardMax_ >= 3 &&
                  anySuspect(fcur)) {
                thetaCur(i, 0) += hhh;
                fnext2          = fdoubles(thetaCur);
                fcur = (-11.0*fx + 18*fup -
                        9.0*fnext + 2.0*fnext2).array()/(6.0*hhh)*scaleC_(i, 0);
                Js.col(i) = fcur;
              } else {
                Js.col(i)       =  fcur;
              }
            } else {
              Js.col(i)       = fcur;
            }
          }
        }
        fx = fdoubles(thetaIn); // This also restores g_
        for (int i = 0; i < ncmt_ + oral0_; i++) {
          Asave_[i] = fx(i, 0);
        }
      }

      // Ref, not Matrix -- see getJacCp: a Map argument would materialize a
      // heap-allocated temporary on every call.
      double getVc(const Eigen::Ref<const Eigen::Matrix<double, Eigen::Dynamic, 1> >& theta) {
        int sw = ncmt_*100 + trans_;
        switch (sw) {
        case 311:
          return 1.0/(1.0/theta(1, 0) + theta(3, 0) + theta(5, 0));
          break;
        case 211:
          return 1.0/(1.0/theta(1, 0) + theta(3, 0));
          break;
          // Note 111 is the as simply using volume (included below)
        case 310:
          return 1.0/(theta(1, 0) + theta(3, 0) + theta(5, 0));
          break;
        case 210:
          return 1.0/(theta(1, 0) + theta(3, 0));
          break;
        case 110:
          return 1.0/(theta(1, 0));
          break;

        case 101:
        case 102:
        case 111:
        case 201:
        case 202:
        case 203:
        case 204:
        case 205:
        case 301:
        case 302:
          return theta(1, 0);
          break;
        default:
          REprintf("Unknown linCmt; sw: %d cmt: %d trans: %d\n", sw, ncmt_, trans_);
          return NA_REAL;
        }
        return NA_REAL;
      }

      // theta is an Eigen::Ref, not a Matrix.  Every caller passes an
      // Eigen::Map over the per-block theta buffer, and a Map does not bind
      // to `const Matrix&` -- it MATERIALIZES one, which for a dynamic
      // vector is a heap allocation and a copy on EVERY call.  This is on
      // the per-row path of a FOCEi fit, so that temporary showed up as its
      // own entry in the profile.  Ref binds the Map directly.
      void
      getJacCp(const Eigen::Matrix<double, -1, -1>& J0,
               const Eigen::VectorXd& ret0,
               const Eigen::Ref<const Eigen::Matrix<double, Eigen::Dynamic, 1> >& theta,
               Eigen::Matrix<double, Eigen::Dynamic, 1>& Jf) {
        // no per-call temporaries: J is an expression over J0's central row
        auto J = J0.row(oral0_).transpose();
        Jf = J;

        double v = getVc(theta);
        const int sw = ncmt_*100 + trans_;
        double s = 0.0;  // the factor multiplying central(x) in the derivative
        int nv = 0;      // number of volume/clearance-type parameters
        bool recip = false;  // true when the first term is 1/theta(1)
        switch (sw) {
        case 311: // v = 1.0/(1.0/theta(1, 0) + theta(3, 0) + theta(5, 0));
          s = 1.0/theta(1, 0) + theta(3, 0) + theta(5, 0);
          nv = 3; recip = true;
          break;
        case 211: // v = 1.0/(1.0/theta(1, 0) + theta(3, 0));
          s = 1.0/theta(1, 0) + theta(3, 0);
          nv = 2; recip = true;
          break;
        case 310: // v = 1.0/(theta(1, 0) + theta(3, 0) + theta(5, 0));
          s = theta(1, 0) + theta(3, 0) + theta(5, 0);
          nv = 3;
          break;
        case 210: // v = 1.0/(theta(1, 0) + theta(3, 0));
          s = theta(1, 0) + theta(3, 0);
          nv = 2;
          break;
        case 110: // v = 1.0/(theta(1, 0));
          s = theta(1, 0);
          nv = 1;
          break;
        default:
          break;
        }
        const int np = getNpars();
        if (nv == 0) {
          // D(central(x)/v, x): the volume is theta(1, 0)
          for (int i = 0; i < np; i++) {
            if (i == 1) {
              Jf(i, 0) = -ret0(oral0_, 0)/(v*v) + J(i, 0) / v;
            } else {
              Jf(i, 0) = J(i, 0)  / v;
            }
          }
          return;
        }
        // D(central(x)*s, x): the odd parameters 1, 3, 5 enter s
        for (int i = 0; i < np; i++) {
          if (i == 1 && recip) {
            Jf(i, 0) = -ret0(oral0_, 0)/(theta(1, 0)*theta(1, 0)) + J(i, 0)*s;
          } else if ((i & 1) == 1 && i < 2*nv) {
            Jf(i, 0) = ret0(oral0_, 0) + J(i, 0)*s;
          } else {
            Jf(i, 0) = J(i, 0) * s;
          }
        }
      }

      //' Right-hand side of the linear compartment system at given amounts
      //'
      //' dA/dt = M A + r, with M built from the micro-constants (k10/k12/k21/
      //' k13/k31 and ka) and r the infusion rates set by `setPtr()` (depot
      //' first when oral, then central).
      //'
      //' This is the moving-boundary (dose-time) sensitivity of the system: a
      //' linear system whose WHOLE input is delayed by L solves
      //' A(t; L) = A(t - L; 0), so dA/dL = -dA/dt exactly, at every t and for
      //' any dosing regimen (bolus, infusion or steady state).  It holds only
      //' while every dose feeding the system carries that same L.
      //'
      //' Templated on the scalar: a jet (see linCmtJet.h) carries d(dA/dt)/d(theta) when the
      //' amounts and the micro constants are jets.
      //'
      //' @param A Current amounts.
      //' @param g Micro-constant matrix from `macros2micros()`.
      //' @param ka Absorption rate (ignored when not oral).
      //' @param rate Infusion rates, depot first when oral (`getNrate()` long).
      //' @param out Filled with dA/dt; resized by the caller.
      //'
      //' @return nothing, updates `out` instead
      template <typename T>
      void dAdt(const Eigen::Matrix<T, Eigen::Dynamic, 1>& A,
                const Eigen::Matrix<T, Eigen::Dynamic, 2>& g,
                const T& ka, const double *rate,
                Eigen::Matrix<T, Eigen::Dynamic, 1>& out) const {
        const int c = oral0_;  // central compartment index
        out.setZero();
        if (oral0_) {
          out(0, 0) = -ka * A(0, 0) + rate[0];
          out(c, 0) = ka * A(0, 0) + rate[1];
        } else {
          out(c, 0) = rate[0];
        }
        out(c, 0) -= g(0, 1) * A(c, 0);
        if (ncmt_ >= 2) {
          out(c, 0)     += -g(1, 0) * A(c, 0) + g(1, 1) * A(c + 1, 0);
          out(c + 1, 0)  =  g(1, 0) * A(c, 0) - g(1, 1) * A(c + 1, 0);
          if (ncmt_ >= 3) {
            out(c, 0)     += -g(2, 0) * A(c, 0) + g(2, 1) * A(c + 2, 0);
            out(c + 2, 0)  =  g(2, 0) * A(c, 0) - g(2, 1) * A(c + 2, 0);
          }
        }
      }

      //' Advance an arbitrary state vector over the current `dt_`
      //'
      //' The kernel (`linCmtStan1/2/3`) is affine in the starting amounts and
      //' in the rate, so the same call that advances the amounts advances any
      //' other vector obeying the same dynamics -- which is what the
      //' per-origin decomposition of the amounts needs (see
      //' `rx_solving_options_ind::linCmtOrigin`).  `rate` temporarily replaces
      //' the rate pointer `setPtr()` installed, so the caller can supply a
      //' masked rate; it is restored before returning.  `dt_` must already be
      //' set for the interval.
      //'
      //' @param in Vector at the start of the interval.
      //' @param g Micro-constant matrix from `macros2micros()`.
      //' @param ka Absorption rate (ignored when not oral).
      //' @param rate Rates for this vector, `getNrate()` long.
      //' @param out Filled with the advanced vector.
      //'
      //' @return nothing, updates `out` instead
      template <typename T>
      void advanceWithRate(const Eigen::Matrix<T, Eigen::Dynamic, 1>& in,
                           const Eigen::Matrix<T, Eigen::Dynamic, 2>& g,
                           T ka, const double *rate,
                           Eigen::Matrix<T, Eigen::Dynamic, 1>& out) {
        double *saveRate = rate_;
        rate_ = const_cast<double*>(rate);
        out.resize(ncmt_ + oral0_);
        out.setZero();
        linCmtStep<T>(g, in, ka, out);
        rate_ = saveRate;
      }

      double adjustF(const Eigen::VectorXd& ret0,
                     const Eigen::Ref<const Eigen::Matrix<double, Eigen::Dynamic, 1> >& theta,
                     double &vc) {
        vc = getVc(theta);
        return ret0(oral0_, 0) / vc;
      }

      double adjustF(const Eigen::VectorXd& ret0,
                     const Eigen::Ref<const Eigen::Matrix<double, Eigen::Dynamic, 1> >& theta) {
        double vc=0;
        return adjustF(ret0, theta, vc);
      }
    };

    // Double initialization need to be outside of the linCmtStan struct
    template <>
    void linCmtStan::saveAlast<double>(const Eigen::Matrix<double, Eigen::Dynamic, 1>& ret0) const {
      for (int i = 0; i < ncmt_ + oral0_; i++) {
        Asave_[i] = ret0(i, 0);
      }
    }

    template <>
    void linCmtStan::printDouble<double>(Eigen::Matrix<double, Eigen::Dynamic, 1> ret0) const {
      Rcpp::print(Rcpp::wrap(ret0));
    }


    template <>
    void linCmtStan::printDouble<double>(double ret0) const {
      Rcpp::print(Rcpp::wrap(ret0));
    }

  } // namespace math
} // namespace stan

#endif
