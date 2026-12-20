#undef HWY_TARGET_INCLUDE
#define HWY_TARGET_INCLUDE "src/kernels_f32.cpp"
#include "hwy/foreach_target.h"  // IWYU pragma: keep

#include <cstddef>

#include "hwy/highway.h"
#include "hwyfftl/detail/dispatch.hpp"
#include "hwyfftl/detail/stockham_inl.hpp"

HWY_BEFORE_NAMESPACE();
namespace hwyfftl {
namespace detail {
namespace HWY_NAMESPACE {

void StockhamPassF32(size_t radix, size_t l_size, size_t m_size, int sign,
                     const float* HWY_RESTRICT in, float* HWY_RESTRICT out,
                     const float* HWY_RESTRICT tw_re,
                     const float* HWY_RESTRICT tw_im) noexcept {
  StockhamPassImpl<float>(radix, l_size, m_size, sign, in, out, tw_re, tw_im);
}

const char* ActiveTargetNameF32() noexcept { return CurrentTargetName(); }

bool TargetHas16VecRegsF32() noexcept { return CurrentTargetHas16VecRegs(); }

}  // namespace HWY_NAMESPACE
}  // namespace detail
}  // namespace hwyfftl
HWY_AFTER_NAMESPACE();

#if HWY_ONCE
namespace hwyfftl {
namespace detail {

HWY_EXPORT(StockhamPassF32);
HWY_EXPORT(ActiveTargetNameF32);
HWY_EXPORT(TargetHas16VecRegsF32);

void dispatch_stockham_pass_f32(size_t radix, size_t l_size, size_t m_size,
                                int sign, const float* input, float* output,
                                const float* tw_re,
                                const float* tw_im) noexcept {
  HWY_DYNAMIC_DISPATCH(StockhamPassF32)
  (radix, l_size, m_size, sign, input, output, tw_re, tw_im);
}

const char* active_target_name_f32() noexcept {
  return HWY_DYNAMIC_DISPATCH(ActiveTargetNameF32)();
}

bool target_has_16_vec_regs_f32() noexcept {
  return HWY_DYNAMIC_DISPATCH(TargetHas16VecRegsF32)();
}

}  // namespace detail
}  // namespace hwyfftl
#endif
