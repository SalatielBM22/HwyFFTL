#if defined(HWYFFTL_DETAIL_COMPLEX_VEC_HPP_) == defined(HWY_TARGET_TOGGLE)
#ifdef HWYFFTL_DETAIL_COMPLEX_VEC_HPP_
#undef HWYFFTL_DETAIL_COMPLEX_VEC_HPP_
#else
#define HWYFFTL_DETAIL_COMPLEX_VEC_HPP_
#endif

#include "hwy/highway.h"

HWY_BEFORE_NAMESPACE();
namespace hwyfftl {
namespace detail {
namespace HWY_NAMESPACE {

namespace hn = hwy::HWY_NAMESPACE;

template <typename T>
inline constexpr T kHalf = static_cast<T>(0.5);

template <typename T>
inline constexpr T kSqrt3_2 =
    static_cast<T>(0.86602540378443864676372317075293618347140262690519);

template <typename T>
inline constexpr T kSqrt2_2 =
    static_cast<T>(0.70710678118654752440084436210484903928483593768847);

template <typename T>
inline constexpr T kCos2Pi5 =
    static_cast<T>(0.30901699437494742410229341718281905886015458990288);

template <typename T>
inline constexpr T kSin2Pi5 =
    static_cast<T>(0.95105651629515357211643933337938214340569863412575);

template <typename T>
inline constexpr T kCos4Pi5 =
    static_cast<T>(-0.80901699437494742410229341718281905886015458990288);

template <typename T>
inline constexpr T kSin4Pi5 =
    static_cast<T>(0.58778525229247312916870595463907276859765243764315);

// Sizeless-safe complex multiplication: (ar + i*ai) * (br + i*bi).
// Uses NegMulAdd to lower cleanly to fmul+fmls (NEON) / vmul+vfnmadd231 (AVX2).
template <class V>
HWY_INLINE void ComplexMul(V ar, V ai, V br, V bi, V& out_r,
                           V& out_i) noexcept {
  out_r = hn::NegMulAdd(ai, bi, hn::Mul(ar, br));
  out_i = hn::MulAdd(ar, bi, hn::Mul(ai, br));
}

template <typename T>
HWY_INLINE void ScalarComplexMul(T ar, T ai, T br, T bi, T& out_r,
                                 T& out_i) noexcept {
  out_r = ar * br - ai * bi;
  out_i = ar * bi + ai * br;
}

template <int Sign, class V>
HWY_INLINE void Radix4CoreVec(V a0_r, V a0_i, V a1_r, V a1_i, V a2_r, V a2_i,
                              V a3_r, V a3_i, V& z0_r, V& z0_i, V& z1_r,
                              V& z1_i, V& z2_r, V& z2_i, V& z3_r,
                              V& z3_i) noexcept {
  const V t0_r = hn::Add(a0_r, a2_r);
  const V t0_i = hn::Add(a0_i, a2_i);
  const V t1_r = hn::Sub(a0_r, a2_r);
  const V t1_i = hn::Sub(a0_i, a2_i);
  const V t2_r = hn::Add(a1_r, a3_r);
  const V t2_i = hn::Add(a1_i, a3_i);
  const V t3_r = hn::Sub(a1_r, a3_r);
  const V t3_i = hn::Sub(a1_i, a3_i);

  z0_r = hn::Add(t0_r, t2_r);
  z0_i = hn::Add(t0_i, t2_i);
  z2_r = hn::Sub(t0_r, t2_r);
  z2_i = hn::Sub(t0_i, t2_i);

  if constexpr (Sign < 0) {
    z1_r = hn::Add(t1_r, t3_i);
    z1_i = hn::Sub(t1_i, t3_r);
    z3_r = hn::Sub(t1_r, t3_i);
    z3_i = hn::Add(t1_i, t3_r);
  } else {
    z1_r = hn::Sub(t1_r, t3_i);
    z1_i = hn::Add(t1_i, t3_r);
    z3_r = hn::Add(t1_r, t3_i);
    z3_i = hn::Sub(t1_i, t3_r);
  }
}

template <int Sign, typename T>
HWY_INLINE void Radix4CoreScalar(T a0_r, T a0_i, T a1_r, T a1_i, T a2_r,
                                 T a2_i, T a3_r, T a3_i, T& z0_r, T& z0_i,
                                 T& z1_r, T& z1_i, T& z2_r, T& z2_i, T& z3_r,
                                 T& z3_i) noexcept {
  const T t0_r = a0_r + a2_r;
  const T t0_i = a0_i + a2_i;
  const T t1_r = a0_r - a2_r;
  const T t1_i = a0_i - a2_i;
  const T t2_r = a1_r + a3_r;
  const T t2_i = a1_i + a3_i;
  const T t3_r = a1_r - a3_r;
  const T t3_i = a1_i - a3_i;

  z0_r = t0_r + t2_r;
  z0_i = t0_i + t2_i;
  z2_r = t0_r - t2_r;
  z2_i = t0_i - t2_i;

  if constexpr (Sign < 0) {
    z1_r = t1_r + t3_i;
    z1_i = t1_i - t3_r;
    z3_r = t1_r - t3_i;
    z3_i = t1_i + t3_r;
  } else {
    z1_r = t1_r - t3_i;
    z1_i = t1_i + t3_r;
    z3_r = t1_r + t3_i;
    z3_i = t1_i - t3_r;
  }
}

}  // namespace HWY_NAMESPACE
}  // namespace detail
}  // namespace hwyfftl
HWY_AFTER_NAMESPACE();

#endif  // HWYFFTL_DETAIL_COMPLEX_VEC_HPP_
