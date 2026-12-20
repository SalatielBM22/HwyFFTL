#if defined(HWYFFTL_DETAIL_RADIX58_INL_HPP_) == defined(HWY_TARGET_TOGGLE)
#ifdef HWYFFTL_DETAIL_RADIX58_INL_HPP_
#undef HWYFFTL_DETAIL_RADIX58_INL_HPP_
#else
#define HWYFFTL_DETAIL_RADIX58_INL_HPP_
#endif

#include <cstddef>

#include "hwy/highway.h"
#include "hwyfftl/detail/complex_vec.hpp"

HWY_BEFORE_NAMESPACE();
namespace hwyfftl {
namespace detail {
namespace HWY_NAMESPACE {

namespace hn = hwy::HWY_NAMESPACE;

template <int Sign, typename T>
HWY_INLINE void Radix5CoreScalar(T a0_r, T a0_i, T a1_r, T a1_i, T a2_r,
                                 T a2_i, T a3_r, T a3_i, T a4_r, T a4_i,
                                 T& z0_r, T& z0_i, T& z1_r, T& z1_i, T& z2_r,
                                 T& z2_i, T& z3_r, T& z3_i, T& z4_r,
                                 T& z4_i) noexcept {
  constexpr T kS1 = (Sign < 0) ? -kSin2Pi5<T> : kSin2Pi5<T>;
  constexpr T kS2 = (Sign < 0) ? -kSin4Pi5<T> : kSin4Pi5<T>;

  const T t1_r = a1_r + a4_r;
  const T t1_i = a1_i + a4_i;
  const T t2_r = a2_r + a3_r;
  const T t2_i = a2_i + a3_i;
  const T t3_r = a1_r - a4_r;
  const T t3_i = a1_i - a4_i;
  const T t4_r = a2_r - a3_r;
  const T t4_i = a2_i - a3_i;

  z0_r = a0_r + t1_r + t2_r;
  z0_i = a0_i + t1_i + t2_i;

  const T m1_r = a0_r + kCos2Pi5<T> * t1_r + kCos4Pi5<T> * t2_r;
  const T m1_i = a0_i + kCos2Pi5<T> * t1_i + kCos4Pi5<T> * t2_i;
  const T m2_r = a0_r + kCos4Pi5<T> * t1_r + kCos2Pi5<T> * t2_r;
  const T m2_i = a0_i + kCos4Pi5<T> * t1_i + kCos2Pi5<T> * t2_i;

  const T u1_r = kS1 * t3_r + kS2 * t4_r;
  const T u1_i = kS1 * t3_i + kS2 * t4_i;
  const T u2_r = kS2 * t3_r - kS1 * t4_r;
  const T u2_i = kS2 * t3_i - kS1 * t4_i;

  z1_r = m1_r - u1_i;
  z1_i = m1_i + u1_r;
  z4_r = m1_r + u1_i;
  z4_i = m1_i - u1_r;
  z2_r = m2_r - u2_i;
  z2_i = m2_i + u2_r;
  z3_r = m2_r + u2_i;
  z3_i = m2_i - u2_r;
}

template <int Sign, typename T>
void PassRadix5L1(size_t m_size, const T* HWY_RESTRICT in,
                  T* HWY_RESTRICT out) noexcept {
  const T* HWY_RESTRICT in0 = in;
  const T* HWY_RESTRICT in1 = in + 2 * m_size;
  const T* HWY_RESTRICT in2 = in + 4 * m_size;
  const T* HWY_RESTRICT in3 = in + 6 * m_size;
  const T* HWY_RESTRICT in4 = in + 8 * m_size;

  for (size_t mp = 0; mp < m_size; ++mp) {
    T* HWY_RESTRICT o = out + 10 * mp;
    Radix5CoreScalar<Sign>(in0[2 * mp], in0[2 * mp + 1], in1[2 * mp],
                           in1[2 * mp + 1], in2[2 * mp], in2[2 * mp + 1],
                           in3[2 * mp], in3[2 * mp + 1], in4[2 * mp],
                           in4[2 * mp + 1], o[0], o[1], o[2], o[3], o[4],
                           o[5], o[6], o[7], o[8], o[9]);
  }
}

template <int Sign, class D>
void PassRadix5Vec(D d, size_t l_size, size_t m_size,
                   const hn::TFromD<D>* HWY_RESTRICT in,
                   hn::TFromD<D>* HWY_RESTRICT out,
                   const hn::TFromD<D>* HWY_RESTRICT tw_re,
                   const hn::TFromD<D>* HWY_RESTRICT tw_im) noexcept {
  using T = hn::TFromD<D>;
  constexpr T kS1 = (Sign < 0) ? -kSin2Pi5<T> : kSin2Pi5<T>;
  constexpr T kS2 = (Sign < 0) ? -kSin4Pi5<T> : kSin4Pi5<T>;
  const size_t lanes = hn::Lanes(d);
  const size_t arm_stride = 2 * m_size * l_size;

  const auto vc1 = hn::Set(d, kCos2Pi5<T>);
  const auto vc2 = hn::Set(d, kCos4Pi5<T>);
  const auto vs1 = hn::Set(d, kS1);
  const auto vs2 = hn::Set(d, kS2);

  const T* HWY_RESTRICT tw1_r = tw_re;
  const T* HWY_RESTRICT tw1_i = tw_im;
  const T* HWY_RESTRICT tw2_r = tw_re + l_size;
  const T* HWY_RESTRICT tw2_i = tw_im + l_size;
  const T* HWY_RESTRICT tw3_r = tw_re + 2 * l_size;
  const T* HWY_RESTRICT tw3_i = tw_im + 2 * l_size;
  const T* HWY_RESTRICT tw4_r = tw_re + 3 * l_size;
  const T* HWY_RESTRICT tw4_i = tw_im + 3 * l_size;

  for (size_t mp = 0; mp < m_size; ++mp) {
    const T* HWY_RESTRICT in0 = in + 2 * mp * l_size;
    const T* HWY_RESTRICT in1 = in0 + arm_stride;
    const T* HWY_RESTRICT in2 = in1 + arm_stride;
    const T* HWY_RESTRICT in3 = in2 + arm_stride;
    const T* HWY_RESTRICT in4 = in3 + arm_stride;
    T* HWY_RESTRICT out0 = out + 2 * (mp * 5) * l_size;
    T* HWY_RESTRICT out1 = out0 + 2 * l_size;
    T* HWY_RESTRICT out2 = out1 + 2 * l_size;
    T* HWY_RESTRICT out3 = out2 + 2 * l_size;
    T* HWY_RESTRICT out4 = out3 + 2 * l_size;

    size_t l = 0;
    for (; l + lanes <= l_size; l += lanes) {
      hn::Vec<D> a0_r, a0_i, x1_r, x1_i, x2_r, x2_i, x3_r, x3_i, x4_r, x4_i;
      hn::Vec<D> a1_r, a1_i, a2_r, a2_i, a3_r, a3_i, a4_r, a4_i;

      hn::LoadInterleaved2(d, in0 + 2 * l, a0_r, a0_i);
      hn::LoadInterleaved2(d, in1 + 2 * l, x1_r, x1_i);
      hn::LoadInterleaved2(d, in2 + 2 * l, x2_r, x2_i);
      hn::LoadInterleaved2(d, in3 + 2 * l, x3_r, x3_i);
      hn::LoadInterleaved2(d, in4 + 2 * l, x4_r, x4_i);

      ComplexMul(x1_r, x1_i, hn::LoadU(d, tw1_r + l), hn::LoadU(d, tw1_i + l),
                 a1_r, a1_i);
      ComplexMul(x2_r, x2_i, hn::LoadU(d, tw2_r + l), hn::LoadU(d, tw2_i + l),
                 a2_r, a2_i);
      ComplexMul(x3_r, x3_i, hn::LoadU(d, tw3_r + l), hn::LoadU(d, tw3_i + l),
                 a3_r, a3_i);
      ComplexMul(x4_r, x4_i, hn::LoadU(d, tw4_r + l), hn::LoadU(d, tw4_i + l),
                 a4_r, a4_i);

      const auto t1_r = hn::Add(a1_r, a4_r);
      const auto t1_i = hn::Add(a1_i, a4_i);
      const auto t2_r = hn::Add(a2_r, a3_r);
      const auto t2_i = hn::Add(a2_i, a3_i);
      const auto t3_r = hn::Sub(a1_r, a4_r);
      const auto t3_i = hn::Sub(a1_i, a4_i);
      const auto t4_r = hn::Sub(a2_r, a3_r);
      const auto t4_i = hn::Sub(a2_i, a3_i);

      hn::StoreInterleaved2(hn::Add(a0_r, hn::Add(t1_r, t2_r)),
                            hn::Add(a0_i, hn::Add(t1_i, t2_i)), d,
                            out0 + 2 * l);

      const auto m1_r = hn::MulAdd(vc2, t2_r, hn::MulAdd(vc1, t1_r, a0_r));
      const auto m1_i = hn::MulAdd(vc2, t2_i, hn::MulAdd(vc1, t1_i, a0_i));
      const auto m2_r = hn::MulAdd(vc1, t2_r, hn::MulAdd(vc2, t1_r, a0_r));
      const auto m2_i = hn::MulAdd(vc1, t2_i, hn::MulAdd(vc2, t1_i, a0_i));

      const auto u1_r = hn::MulAdd(vs2, t4_r, hn::Mul(vs1, t3_r));
      const auto u1_i = hn::MulAdd(vs2, t4_i, hn::Mul(vs1, t3_i));
      const auto u2_r = hn::NegMulAdd(vs1, t4_r, hn::Mul(vs2, t3_r));
      const auto u2_i = hn::NegMulAdd(vs1, t4_i, hn::Mul(vs2, t3_i));

      hn::StoreInterleaved2(hn::Sub(m1_r, u1_i), hn::Add(m1_i, u1_r), d,
                            out1 + 2 * l);
      hn::StoreInterleaved2(hn::Sub(m2_r, u2_i), hn::Add(m2_i, u2_r), d,
                            out2 + 2 * l);
      hn::StoreInterleaved2(hn::Add(m2_r, u2_i), hn::Sub(m2_i, u2_r), d,
                            out3 + 2 * l);
      hn::StoreInterleaved2(hn::Add(m1_r, u1_i), hn::Sub(m1_i, u1_r), d,
                            out4 + 2 * l);
    }
    for (; l < l_size; ++l) {
      T a1_r, a1_i, a2_r, a2_i, a3_r, a3_i, a4_r, a4_i;
      ScalarComplexMul(in1[2 * l], in1[2 * l + 1], tw1_r[l], tw1_i[l], a1_r,
                       a1_i);
      ScalarComplexMul(in2[2 * l], in2[2 * l + 1], tw2_r[l], tw2_i[l], a2_r,
                       a2_i);
      ScalarComplexMul(in3[2 * l], in3[2 * l + 1], tw3_r[l], tw3_i[l], a3_r,
                       a3_i);
      ScalarComplexMul(in4[2 * l], in4[2 * l + 1], tw4_r[l], tw4_i[l], a4_r,
                       a4_i);
      Radix5CoreScalar<Sign>(in0[2 * l], in0[2 * l + 1], a1_r, a1_i, a2_r,
                             a2_i, a3_r, a3_i, a4_r, a4_i, out0[2 * l],
                             out0[2 * l + 1], out1[2 * l], out1[2 * l + 1],
                             out2[2 * l], out2[2 * l + 1], out3[2 * l],
                             out3[2 * l + 1], out4[2 * l], out4[2 * l + 1]);
    }
  }
}

template <int Sign, typename T>
HWY_INLINE void Radix8CombineScalar(T e0_r, T e0_i, T e1_r, T e1_i, T e2_r,
                                    T e2_i, T e3_r, T e3_i, T o0_r, T o0_i,
                                    T o1_r, T o1_i, T o2_r, T o2_i, T o3_r,
                                    T o3_i, T& z0_r, T& z0_i, T& z1_r, T& z1_i,
                                    T& z2_r, T& z2_i, T& z3_r, T& z3_i,
                                    T& z4_r, T& z4_i, T& z5_r, T& z5_i,
                                    T& z6_r, T& z6_i, T& z7_r,
                                    T& z7_i) noexcept {
  constexpr T kC = kSqrt2_2<T>;
  T w1_r, w1_i, w2_r, w2_i, w3_r, w3_i;
  if constexpr (Sign < 0) {
    w1_r = kC * (o1_r + o1_i);
    w1_i = kC * (o1_i - o1_r);
    w2_r = o2_i;
    w2_i = -o2_r;
    w3_r = kC * (o3_i - o3_r);
    w3_i = -kC * (o3_r + o3_i);
  } else {
    w1_r = kC * (o1_r - o1_i);
    w1_i = kC * (o1_i + o1_r);
    w2_r = -o2_i;
    w2_i = o2_r;
    w3_r = -kC * (o3_r + o3_i);
    w3_i = kC * (o3_r - o3_i);
  }

  z0_r = e0_r + o0_r;
  z0_i = e0_i + o0_i;
  z4_r = e0_r - o0_r;
  z4_i = e0_i - o0_i;
  z1_r = e1_r + w1_r;
  z1_i = e1_i + w1_i;
  z5_r = e1_r - w1_r;
  z5_i = e1_i - w1_i;
  z2_r = e2_r + w2_r;
  z2_i = e2_i + w2_i;
  z6_r = e2_r - w2_r;
  z6_i = e2_i - w2_i;
  z3_r = e3_r + w3_r;
  z3_i = e3_i + w3_i;
  z7_r = e3_r - w3_r;
  z7_i = e3_i - w3_i;
}

template <int Sign, typename T>
void PassRadix8L1(size_t m_size, const T* HWY_RESTRICT in,
                  T* HWY_RESTRICT out) noexcept {
  const size_t s = 2 * m_size;
  for (size_t mp = 0; mp < m_size; ++mp) {
    const T* p = in + 2 * mp;
    T e0_r, e0_i, e1_r, e1_i, e2_r, e2_i, e3_r, e3_i;
    T o0_r, o0_i, o1_r, o1_i, o2_r, o2_i, o3_r, o3_i;
    Radix4CoreScalar<Sign>(p[0], p[1], p[2 * s], p[2 * s + 1], p[4 * s],
                           p[4 * s + 1], p[6 * s], p[6 * s + 1], e0_r, e0_i,
                           e1_r, e1_i, e2_r, e2_i, e3_r, e3_i);
    Radix4CoreScalar<Sign>(p[s], p[s + 1], p[3 * s], p[3 * s + 1], p[5 * s],
                           p[5 * s + 1], p[7 * s], p[7 * s + 1], o0_r, o0_i,
                           o1_r, o1_i, o2_r, o2_i, o3_r, o3_i);
    T* HWY_RESTRICT o = out + 16 * mp;
    Radix8CombineScalar<Sign>(e0_r, e0_i, e1_r, e1_i, e2_r, e2_i, e3_r, e3_i,
                              o0_r, o0_i, o1_r, o1_i, o2_r, o2_i, o3_r, o3_i,
                              o[0], o[1], o[2], o[3], o[4], o[5], o[6], o[7],
                              o[8], o[9], o[10], o[11], o[12], o[13], o[14],
                              o[15]);
  }
}

template <int Sign, class D>
void PassRadix8Vec(D d, size_t l_size, size_t m_size,
                   const hn::TFromD<D>* HWY_RESTRICT in,
                   hn::TFromD<D>* HWY_RESTRICT out,
                   const hn::TFromD<D>* HWY_RESTRICT tw_re,
                   const hn::TFromD<D>* HWY_RESTRICT tw_im) noexcept {
  using T = hn::TFromD<D>;
  const size_t lanes = hn::Lanes(d);
  const size_t arm_stride = 2 * m_size * l_size;
  const auto vc = hn::Set(d, kSqrt2_2<T>);

  for (size_t mp = 0; mp < m_size; ++mp) {
    const T* HWY_RESTRICT base_in = in + 2 * mp * l_size;
    T* HWY_RESTRICT base_out = out + 2 * (mp * 8) * l_size;

    size_t l = 0;
    for (; l + lanes <= l_size; l += lanes) {
      auto load_tw = [&](size_t q, hn::Vec<D>& ar, hn::Vec<D>& ai) HWY_INLINE {
        hn::Vec<D> xr, xi;
        hn::LoadInterleaved2(d, base_in + q * arm_stride + 2 * l, xr, xi);
        const size_t off = (q - 1) * l_size + l;
        ComplexMul(xr, xi, hn::LoadU(d, tw_re + off), hn::LoadU(d, tw_im + off),
                   ar, ai);
      };

      hn::Vec<D> a0_r, a0_i, a2_r, a2_i, a4_r, a4_i, a6_r, a6_i;
      hn::LoadInterleaved2(d, base_in + 2 * l, a0_r, a0_i);
      load_tw(2, a2_r, a2_i);
      load_tw(4, a4_r, a4_i);
      load_tw(6, a6_r, a6_i);

      hn::Vec<D> e0_r, e0_i, e1_r, e1_i, e2_r, e2_i, e3_r, e3_i;
      Radix4CoreVec<Sign>(a0_r, a0_i, a2_r, a2_i, a4_r, a4_i, a6_r, a6_i, e0_r,
                          e0_i, e1_r, e1_i, e2_r, e2_i, e3_r, e3_i);

      hn::Vec<D> a1_r, a1_i, a3_r, a3_i, a5_r, a5_i, a7_r, a7_i;
      load_tw(1, a1_r, a1_i);
      load_tw(3, a3_r, a3_i);
      load_tw(5, a5_r, a5_i);
      load_tw(7, a7_r, a7_i);

      hn::Vec<D> o0_r, o0_i, o1_r, o1_i, o2_r, o2_i, o3_r, o3_i;
      Radix4CoreVec<Sign>(a1_r, a1_i, a3_r, a3_i, a5_r, a5_i, a7_r, a7_i, o0_r,
                          o0_i, o1_r, o1_i, o2_r, o2_i, o3_r, o3_i);

      hn::Vec<D> w1_r, w1_i, w2_r, w2_i, w3_r, w3_i;
      if constexpr (Sign < 0) {
        w1_r = hn::Mul(vc, hn::Add(o1_r, o1_i));
        w1_i = hn::Mul(vc, hn::Sub(o1_i, o1_r));
        w2_r = o2_i;
        w2_i = hn::Neg(o2_r);
        w3_r = hn::Mul(vc, hn::Sub(o3_i, o3_r));
        w3_i = hn::Neg(hn::Mul(vc, hn::Add(o3_r, o3_i)));
      } else {
        w1_r = hn::Mul(vc, hn::Sub(o1_r, o1_i));
        w1_i = hn::Mul(vc, hn::Add(o1_i, o1_r));
        w2_r = hn::Neg(o2_i);
        w2_i = o2_r;
        w3_r = hn::Neg(hn::Mul(vc, hn::Add(o3_r, o3_i)));
        w3_i = hn::Mul(vc, hn::Sub(o3_r, o3_i));
      }

      const size_t s_out = 2 * l_size;
      hn::StoreInterleaved2(hn::Add(e0_r, o0_r), hn::Add(e0_i, o0_i), d,
                            base_out + 0 * s_out + 2 * l);
      hn::StoreInterleaved2(hn::Add(e1_r, w1_r), hn::Add(e1_i, w1_i), d,
                            base_out + 1 * s_out + 2 * l);
      hn::StoreInterleaved2(hn::Add(e2_r, w2_r), hn::Add(e2_i, w2_i), d,
                            base_out + 2 * s_out + 2 * l);
      hn::StoreInterleaved2(hn::Add(e3_r, w3_r), hn::Add(e3_i, w3_i), d,
                            base_out + 3 * s_out + 2 * l);
      hn::StoreInterleaved2(hn::Sub(e0_r, o0_r), hn::Sub(e0_i, o0_i), d,
                            base_out + 4 * s_out + 2 * l);
      hn::StoreInterleaved2(hn::Sub(e1_r, w1_r), hn::Sub(e1_i, w1_i), d,
                            base_out + 5 * s_out + 2 * l);
      hn::StoreInterleaved2(hn::Sub(e2_r, w2_r), hn::Sub(e2_i, w2_i), d,
                            base_out + 6 * s_out + 2 * l);
      hn::StoreInterleaved2(hn::Sub(e3_r, w3_r), hn::Sub(e3_i, w3_i), d,
                            base_out + 7 * s_out + 2 * l);
    }
    for (; l < l_size; ++l) {
      auto ld = [&](size_t q, T& ar, T& ai) {
        const T* p = base_in + q * arm_stride + 2 * l;
        const size_t off = (q - 1) * l_size + l;
        ScalarComplexMul(p[0], p[1], tw_re[off], tw_im[off], ar, ai);
      };
      T a1_r, a1_i, a2_r, a2_i, a3_r, a3_i, a4_r, a4_i, a5_r, a5_i, a6_r, a6_i,
          a7_r, a7_i;
      ld(1, a1_r, a1_i);
      ld(2, a2_r, a2_i);
      ld(3, a3_r, a3_i);
      ld(4, a4_r, a4_i);
      ld(5, a5_r, a5_i);
      ld(6, a6_r, a6_i);
      ld(7, a7_r, a7_i);

      T e0_r, e0_i, e1_r, e1_i, e2_r, e2_i, e3_r, e3_i;
      T o0_r, o0_i, o1_r, o1_i, o2_r, o2_i, o3_r, o3_i;
      Radix4CoreScalar<Sign>(base_in[2 * l], base_in[2 * l + 1], a2_r, a2_i,
                             a4_r, a4_i, a6_r, a6_i, e0_r, e0_i, e1_r, e1_i,
                             e2_r, e2_i, e3_r, e3_i);
      Radix4CoreScalar<Sign>(a1_r, a1_i, a3_r, a3_i, a5_r, a5_i, a7_r, a7_i,
                             o0_r, o0_i, o1_r, o1_i, o2_r, o2_i, o3_r, o3_i);

      const size_t s_out = 2 * l_size;
      Radix8CombineScalar<Sign>(
          e0_r, e0_i, e1_r, e1_i, e2_r, e2_i, e3_r, e3_i, o0_r, o0_i, o1_r,
          o1_i, o2_r, o2_i, o3_r, o3_i, base_out[0 * s_out + 2 * l],
          base_out[0 * s_out + 2 * l + 1], base_out[1 * s_out + 2 * l],
          base_out[1 * s_out + 2 * l + 1], base_out[2 * s_out + 2 * l],
          base_out[2 * s_out + 2 * l + 1], base_out[3 * s_out + 2 * l],
          base_out[3 * s_out + 2 * l + 1], base_out[4 * s_out + 2 * l],
          base_out[4 * s_out + 2 * l + 1], base_out[5 * s_out + 2 * l],
          base_out[5 * s_out + 2 * l + 1], base_out[6 * s_out + 2 * l],
          base_out[6 * s_out + 2 * l + 1], base_out[7 * s_out + 2 * l],
          base_out[7 * s_out + 2 * l + 1]);
    }
  }
}

}  // namespace HWY_NAMESPACE
}  // namespace detail
}  // namespace hwyfftl
HWY_AFTER_NAMESPACE();

#endif  // HWYFFTL_DETAIL_RADIX58_INL_HPP_
