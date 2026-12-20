#if defined(HWYFFTL_DETAIL_STOCKHAM_INL_HPP_) == defined(HWY_TARGET_TOGGLE)
#ifdef HWYFFTL_DETAIL_STOCKHAM_INL_HPP_
#undef HWYFFTL_DETAIL_STOCKHAM_INL_HPP_
#else
#define HWYFFTL_DETAIL_STOCKHAM_INL_HPP_
#endif

#include <cstddef>

#include "hwy/highway.h"
#include "hwyfftl/detail/radix234_inl.hpp"
#include "hwyfftl/detail/radix58_inl.hpp"

HWY_BEFORE_NAMESPACE();
namespace hwyfftl {
namespace detail {
namespace HWY_NAMESPACE {

namespace hn = hwy::HWY_NAMESPACE;

template <int Sign, class D>
void RunRadixTag(D d, size_t radix, size_t l_size, size_t m_size,
                 const hn::TFromD<D>* HWY_RESTRICT in,
                 hn::TFromD<D>* HWY_RESTRICT out,
                 const hn::TFromD<D>* HWY_RESTRICT tw_re,
                 const hn::TFromD<D>* HWY_RESTRICT tw_im) noexcept {
  switch (radix) {
    case 2:
      PassRadix2Vec(d, l_size, m_size, in, out, tw_re, tw_im);
      break;
    case 3:
      PassRadix3Vec<Sign>(d, l_size, m_size, in, out, tw_re, tw_im);
      break;
    case 4:
      PassRadix4Vec<Sign>(d, l_size, m_size, in, out, tw_re, tw_im);
      break;
    case 5:
      PassRadix5Vec<Sign>(d, l_size, m_size, in, out, tw_re, tw_im);
      break;
    case 8:
      PassRadix8Vec<Sign>(d, l_size, m_size, in, out, tw_re, tw_im);
      break;
    default:
      break;
  }
}

template <int Sign, typename T>
void RunRadixL1(size_t radix, size_t m_size, const T* HWY_RESTRICT in,
                T* HWY_RESTRICT out) noexcept {
  const hn::ScalableTag<T> d;
  switch (radix) {
    case 2:
      PassRadix2L1(d, m_size, in, out);
      break;
    case 3:
      PassRadix3L1<Sign>(m_size, in, out);
      break;
    case 4:
      PassRadix4L1<Sign>(m_size, in, out);
      break;
    case 5:
      PassRadix5L1<Sign>(m_size, in, out);
      break;
    case 8:
      PassRadix8L1<Sign>(m_size, in, out);
      break;
    default:
      break;
  }
}

template <int Sign, typename T>
void StockhamPassSigned(size_t radix, size_t l_size, size_t m_size,
                        const T* HWY_RESTRICT in, T* HWY_RESTRICT out,
                        const T* HWY_RESTRICT tw_re,
                        const T* HWY_RESTRICT tw_im) noexcept {
  if (l_size == 1) {
    RunRadixL1<Sign>(radix, m_size, in, out);
    return;
  }

  const hn::ScalableTag<T> df;
  if (l_size >= hn::Lanes(df)) {
    RunRadixTag<Sign>(df, radix, l_size, m_size, in, out, tw_re, tw_im);
  } else if (l_size >= 4) {
    const hn::CappedTag<T, 4> d4;
    RunRadixTag<Sign>(d4, radix, l_size, m_size, in, out, tw_re, tw_im);
  } else {
    const hn::CappedTag<T, 2> d2;
    RunRadixTag<Sign>(d2, radix, l_size, m_size, in, out, tw_re, tw_im);
  }
}

template <typename T>
void StockhamPassImpl(size_t radix, size_t l_size, size_t m_size, int sign,
                      const T* HWY_RESTRICT in, T* HWY_RESTRICT out,
                      const T* HWY_RESTRICT tw_re,
                      const T* HWY_RESTRICT tw_im) noexcept {
  if (sign < 0) {
    StockhamPassSigned<-1>(radix, l_size, m_size, in, out, tw_re, tw_im);
  } else {
    StockhamPassSigned<1>(radix, l_size, m_size, in, out, tw_re, tw_im);
  }
}

HWY_INLINE const char* CurrentTargetName() noexcept {
  return hwy::TargetName(HWY_TARGET);
}

HWY_INLINE bool CurrentTargetHas16VecRegs() noexcept {
#if HWY_ARCH_X86
  return HWY_MAX_BYTES < 64;
#else
  return false;
#endif
}

}  // namespace HWY_NAMESPACE
}  // namespace detail
}  // namespace hwyfftl
HWY_AFTER_NAMESPACE();

#endif  // HWYFFTL_DETAIL_STOCKHAM_INL_HPP_
