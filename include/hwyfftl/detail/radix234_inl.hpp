#if defined(HWYFFTL_DETAIL_RADIX234_INL_HPP_) == defined(HWY_TARGET_TOGGLE)
#ifdef HWYFFTL_DETAIL_RADIX234_INL_HPP_
#undef HWYFFTL_DETAIL_RADIX234_INL_HPP_
#else
#define HWYFFTL_DETAIL_RADIX234_INL_HPP_
#endif

#include <cstddef>

#include "hwy/highway.h"
#include "hwyfftl/detail/complex_vec.hpp"

HWY_BEFORE_NAMESPACE();
namespace hwyfftl {
namespace detail {
namespace HWY_NAMESPACE {

namespace hn = hwy::HWY_NAMESPACE;

template <class D>
void PassRadix2L1(D d, size_t m_size,
                  const hn::TFromD<D>* HWY_RESTRICT in,
                  hn::TFromD<D>* HWY_RESTRICT out) noexcept {
  using T = hn::TFromD<D>;
  const size_t lanes = hn::Lanes(d);
  const T* HWY_RESTRICT in0 = in;
  const T* HWY_RESTRICT in1 = in + 2 * m_size;

  size_t mp = 0;
  for (; mp + lanes <= m_size; mp += lanes) {
    hn::Vec<D> a0_r, a0_i, a1_r, a1_i;
    hn::LoadInterleaved2(d, in0 + 2 * mp, a0_r, a0_i);
    hn::LoadInterleaved2(d, in1 + 2 * mp, a1_r, a1_i);
    const auto z0_r = hn::Add(a0_r, a1_r);
    const auto z0_i = hn::Add(a0_i, a1_i);
    const auto z1_r = hn::Sub(a0_r, a1_r);
    const auto z1_i = hn::Sub(a0_i, a1_i);
    hn::StoreInterleaved4(z0_r, z0_i, z1_r, z1_i, d, out + 4 * mp);
  }
  for (; mp < m_size; ++mp) {
    const T a0_r = in0[2 * mp];
    const T a0_i = in0[2 * mp + 1];
    const T a1_r = in1[2 * mp];
    const T a1_i = in1[2 * mp + 1];
    out[4 * mp + 0] = a0_r + a1_r;
    out[4 * mp + 1] = a0_i + a1_i;
    out[4 * mp + 2] = a0_r - a1_r;
    out[4 * mp + 3] = a0_i - a1_i;
  }
}

template <class D>
void PassRadix2Vec(D d, size_t l_size, size_t m_size,
                   const hn::TFromD<D>* HWY_RESTRICT in,
                   hn::TFromD<D>* HWY_RESTRICT out,
                   const hn::TFromD<D>* HWY_RESTRICT tw_re,
                   const hn::TFromD<D>* HWY_RESTRICT tw_im) noexcept {
  using T = hn::TFromD<D>;
  const size_t lanes = hn::Lanes(d);
  const size_t arm_stride = 2 * m_size * l_size;

  for (size_t mp = 0; mp < m_size; ++mp) {
    const T* HWY_RESTRICT in0 = in + 2 * mp * l_size;
    const T* HWY_RESTRICT in1 = in0 + arm_stride;
    T* HWY_RESTRICT out0 = out + 2 * (mp * 2) * l_size;
    T* HWY_RESTRICT out1 = out0 + 2 * l_size;

    size_t l = 0;
    for (; l + lanes <= l_size; l += lanes) {
      hn::Vec<D> a0_r, a0_i, x1_r, x1_i, a1_r, a1_i;
      hn::LoadInterleaved2(d, in0 + 2 * l, a0_r, a0_i);
      hn::LoadInterleaved2(d, in1 + 2 * l, x1_r, x1_i);
      const auto w1_r = hn::LoadU(d, tw_re + l);
      const auto w1_i = hn::LoadU(d, tw_im + l);
      ComplexMul(x1_r, x1_i, w1_r, w1_i, a1_r, a1_i);

      hn::StoreInterleaved2(hn::Add(a0_r, a1_r), hn::Add(a0_i, a1_i), d,
                            out0 + 2 * l);
      hn::StoreInterleaved2(hn::Sub(a0_r, a1_r), hn::Sub(a0_i, a1_i), d,
                            out1 + 2 * l);
    }
    for (; l < l_size; ++l) {
      const T a0_r = in0[2 * l];
      const T a0_i = in0[2 * l + 1];
      T a1_r, a1_i;
      ScalarComplexMul(in1[2 * l], in1[2 * l + 1], tw_re[l], tw_im[l], a1_r,
                       a1_i);
      out0[2 * l] = a0_r + a1_r;
      out0[2 * l + 1] = a0_i + a1_i;
      out1[2 * l] = a0_r - a1_r;
      out1[2 * l + 1] = a0_i - a1_i;
    }
  }
}

template <int Sign, typename T>
void PassRadix3L1(size_t m_size, const T* HWY_RESTRICT in,
                  T* HWY_RESTRICT out) noexcept {
  constexpr T kS3 = (Sign < 0) ? -kSqrt3_2<T> : kSqrt3_2<T>;
  const T* HWY_RESTRICT in0 = in;
  const T* HWY_RESTRICT in1 = in + 2 * m_size;
  const T* HWY_RESTRICT in2 = in + 4 * m_size;

  for (size_t mp = 0; mp < m_size; ++mp) {
    const T a0_r = in0[2 * mp];
    const T a0_i = in0[2 * mp + 1];
    const T a1_r = in1[2 * mp];
    const T a1_i = in1[2 * mp + 1];
    const T a2_r = in2[2 * mp];
    const T a2_i = in2[2 * mp + 1];

    const T t1_r = a1_r + a2_r;
    const T t1_i = a1_i + a2_i;
    const T t2_r = a1_r - a2_r;
    const T t2_i = a1_i - a2_i;

    const T m1_r = a0_r - kHalf<T> * t1_r;
    const T m1_i = a0_i - kHalf<T> * t1_i;
    const T m2_r = -kS3 * t2_i;
    const T m2_i = kS3 * t2_r;

    T* HWY_RESTRICT o = out + 6 * mp;
    o[0] = a0_r + t1_r;
    o[1] = a0_i + t1_i;
    o[2] = m1_r + m2_r;
    o[3] = m1_i + m2_i;
    o[4] = m1_r - m2_r;
    o[5] = m1_i - m2_i;
  }
}

template <int Sign, class D>
void PassRadix3Vec(D d, size_t l_size, size_t m_size,
                   const hn::TFromD<D>* HWY_RESTRICT in,
                   hn::TFromD<D>* HWY_RESTRICT out,
                   const hn::TFromD<D>* HWY_RESTRICT tw_re,
                   const hn::TFromD<D>* HWY_RESTRICT tw_im) noexcept {
  using T = hn::TFromD<D>;
  constexpr T kS3 = (Sign < 0) ? -kSqrt3_2<T> : kSqrt3_2<T>;
  const size_t lanes = hn::Lanes(d);
  const size_t arm_stride = 2 * m_size * l_size;
  const auto v_half = hn::Set(d, kHalf<T>);
  const auto v_neg_s3 = hn::Set(d, -kS3);
  const auto v_pos_s3 = hn::Set(d, kS3);

  const T* HWY_RESTRICT tw1_r = tw_re;
  const T* HWY_RESTRICT tw1_i = tw_im;
  const T* HWY_RESTRICT tw2_r = tw_re + l_size;
  const T* HWY_RESTRICT tw2_i = tw_im + l_size;

  for (size_t mp = 0; mp < m_size; ++mp) {
    const T* HWY_RESTRICT in0 = in + 2 * mp * l_size;
    const T* HWY_RESTRICT in1 = in0 + arm_stride;
    const T* HWY_RESTRICT in2 = in1 + arm_stride;
    T* HWY_RESTRICT out0 = out + 2 * (mp * 3) * l_size;
    T* HWY_RESTRICT out1 = out0 + 2 * l_size;
    T* HWY_RESTRICT out2 = out1 + 2 * l_size;

    size_t l = 0;
    for (; l + lanes <= l_size; l += lanes) {
      hn::Vec<D> a0_r, a0_i, x1_r, x1_i, x2_r, x2_i, a1_r, a1_i, a2_r, a2_i;
      hn::LoadInterleaved2(d, in0 + 2 * l, a0_r, a0_i);
      hn::LoadInterleaved2(d, in1 + 2 * l, x1_r, x1_i);
      hn::LoadInterleaved2(d, in2 + 2 * l, x2_r, x2_i);
      ComplexMul(x1_r, x1_i, hn::LoadU(d, tw1_r + l), hn::LoadU(d, tw1_i + l),
                 a1_r, a1_i);
      ComplexMul(x2_r, x2_i, hn::LoadU(d, tw2_r + l), hn::LoadU(d, tw2_i + l),
                 a2_r, a2_i);

      const auto t1_r = hn::Add(a1_r, a2_r);
      const auto t1_i = hn::Add(a1_i, a2_i);
      const auto t2_r = hn::Sub(a1_r, a2_r);
      const auto t2_i = hn::Sub(a1_i, a2_i);

      const auto m1_r = hn::NegMulAdd(v_half, t1_r, a0_r);
      const auto m1_i = hn::NegMulAdd(v_half, t1_i, a0_i);

      hn::StoreInterleaved2(hn::Add(a0_r, t1_r), hn::Add(a0_i, t1_i), d,
                            out0 + 2 * l);
      hn::StoreInterleaved2(hn::MulAdd(v_neg_s3, t2_i, m1_r),
                            hn::MulAdd(v_pos_s3, t2_r, m1_i), d, out1 + 2 * l);
      hn::StoreInterleaved2(hn::NegMulAdd(v_neg_s3, t2_i, m1_r),
                            hn::NegMulAdd(v_pos_s3, t2_r, m1_i), d,
                            out2 + 2 * l);
    }
    for (; l < l_size; ++l) {
      const T a0_r = in0[2 * l];
      const T a0_i = in0[2 * l + 1];
      T a1_r, a1_i, a2_r, a2_i;
      ScalarComplexMul(in1[2 * l], in1[2 * l + 1], tw1_r[l], tw1_i[l], a1_r,
                       a1_i);
      ScalarComplexMul(in2[2 * l], in2[2 * l + 1], tw2_r[l], tw2_i[l], a2_r,
                       a2_i);

      const T t1_r = a1_r + a2_r;
      const T t1_i = a1_i + a2_i;
      const T t2_r = a1_r - a2_r;
      const T t2_i = a1_i - a2_i;
      const T m1_r = a0_r - kHalf<T> * t1_r;
      const T m1_i = a0_i - kHalf<T> * t1_i;
      const T m2_r = -kS3 * t2_i;
      const T m2_i = kS3 * t2_r;

      out0[2 * l] = a0_r + t1_r;
      out0[2 * l + 1] = a0_i + t1_i;
      out1[2 * l] = m1_r + m2_r;
      out1[2 * l + 1] = m1_i + m2_i;
      out2[2 * l] = m1_r - m2_r;
      out2[2 * l + 1] = m1_i - m2_i;
    }
  }
}

template <int Sign, typename T>
void PassRadix4L1(size_t m_size, const T* HWY_RESTRICT in,
                  T* HWY_RESTRICT out) noexcept {
  const T* HWY_RESTRICT in0 = in;
  const T* HWY_RESTRICT in1 = in + 2 * m_size;
  const T* HWY_RESTRICT in2 = in + 4 * m_size;
  const T* HWY_RESTRICT in3 = in + 6 * m_size;

  for (size_t mp = 0; mp < m_size; ++mp) {
    T* HWY_RESTRICT o = out + 8 * mp;
    Radix4CoreScalar<Sign>(in0[2 * mp], in0[2 * mp + 1], in1[2 * mp],
                           in1[2 * mp + 1], in2[2 * mp], in2[2 * mp + 1],
                           in3[2 * mp], in3[2 * mp + 1], o[0], o[1], o[2],
                           o[3], o[4], o[5], o[6], o[7]);
  }
}

template <int Sign, class D>
void PassRadix4Vec(D d, size_t l_size, size_t m_size,
                   const hn::TFromD<D>* HWY_RESTRICT in,
                   hn::TFromD<D>* HWY_RESTRICT out,
                   const hn::TFromD<D>* HWY_RESTRICT tw_re,
                   const hn::TFromD<D>* HWY_RESTRICT tw_im) noexcept {
  using T = hn::TFromD<D>;
  const size_t lanes = hn::Lanes(d);
  const size_t arm_stride = 2 * m_size * l_size;

  const T* HWY_RESTRICT tw1_r = tw_re;
  const T* HWY_RESTRICT tw1_i = tw_im;
  const T* HWY_RESTRICT tw2_r = tw_re + l_size;
  const T* HWY_RESTRICT tw2_i = tw_im + l_size;
  const T* HWY_RESTRICT tw3_r = tw_re + 2 * l_size;
  const T* HWY_RESTRICT tw3_i = tw_im + 2 * l_size;

  for (size_t mp = 0; mp < m_size; ++mp) {
    const T* HWY_RESTRICT in0 = in + 2 * mp * l_size;
    const T* HWY_RESTRICT in1 = in0 + arm_stride;
    const T* HWY_RESTRICT in2 = in1 + arm_stride;
    const T* HWY_RESTRICT in3 = in2 + arm_stride;
    T* HWY_RESTRICT out0 = out + 2 * (mp * 4) * l_size;
    T* HWY_RESTRICT out1 = out0 + 2 * l_size;
    T* HWY_RESTRICT out2 = out1 + 2 * l_size;
    T* HWY_RESTRICT out3 = out2 + 2 * l_size;

    size_t l = 0;
    for (; l + lanes <= l_size; l += lanes) {
      hn::Vec<D> a0_r, a0_i, x1_r, x1_i, x2_r, x2_i, x3_r, x3_i;
      hn::Vec<D> a1_r, a1_i, a2_r, a2_i, a3_r, a3_i;
      hn::Vec<D> z0_r, z0_i, z1_r, z1_i, z2_r, z2_i, z3_r, z3_i;

      hn::LoadInterleaved2(d, in0 + 2 * l, a0_r, a0_i);
      hn::LoadInterleaved2(d, in1 + 2 * l, x1_r, x1_i);
      hn::LoadInterleaved2(d, in2 + 2 * l, x2_r, x2_i);
      hn::LoadInterleaved2(d, in3 + 2 * l, x3_r, x3_i);

      ComplexMul(x1_r, x1_i, hn::LoadU(d, tw1_r + l), hn::LoadU(d, tw1_i + l),
                 a1_r, a1_i);
      ComplexMul(x2_r, x2_i, hn::LoadU(d, tw2_r + l), hn::LoadU(d, tw2_i + l),
                 a2_r, a2_i);
      ComplexMul(x3_r, x3_i, hn::LoadU(d, tw3_r + l), hn::LoadU(d, tw3_i + l),
                 a3_r, a3_i);

      Radix4CoreVec<Sign>(a0_r, a0_i, a1_r, a1_i, a2_r, a2_i, a3_r, a3_i,
                          z0_r, z0_i, z1_r, z1_i, z2_r, z2_i, z3_r, z3_i);

      hn::StoreInterleaved2(z0_r, z0_i, d, out0 + 2 * l);
      hn::StoreInterleaved2(z1_r, z1_i, d, out1 + 2 * l);
      hn::StoreInterleaved2(z2_r, z2_i, d, out2 + 2 * l);
      hn::StoreInterleaved2(z3_r, z3_i, d, out3 + 2 * l);
    }
    for (; l < l_size; ++l) {
      T a1_r, a1_i, a2_r, a2_i, a3_r, a3_i;
      ScalarComplexMul(in1[2 * l], in1[2 * l + 1], tw1_r[l], tw1_i[l], a1_r,
                       a1_i);
      ScalarComplexMul(in2[2 * l], in2[2 * l + 1], tw2_r[l], tw2_i[l], a2_r,
                       a2_i);
      ScalarComplexMul(in3[2 * l], in3[2 * l + 1], tw3_r[l], tw3_i[l], a3_r,
                       a3_i);
      Radix4CoreScalar<Sign>(in0[2 * l], in0[2 * l + 1], a1_r, a1_i, a2_r,
                             a2_i, a3_r, a3_i, out0[2 * l], out0[2 * l + 1],
                             out1[2 * l], out1[2 * l + 1], out2[2 * l],
                             out2[2 * l + 1], out3[2 * l], out3[2 * l + 1]);
    }
  }
}

}  // namespace HWY_NAMESPACE
}  // namespace detail
}  // namespace hwyfftl
HWY_AFTER_NAMESPACE();

#endif  // HWYFFTL_DETAIL_RADIX234_INL_HPP_
