#undef HWY_TARGET_INCLUDE
#define HWY_TARGET_INCLUDE "src/kernels_f64.cpp"
#include "hwy/foreach_target.h"  // IWYU pragma: keep

#include <cstddef>

#include "hwy/highway.h"
#include "hwyfftl/detail/dispatch.hpp"
#include "hwyfftl/detail/stockham_inl.hpp"

HWY_BEFORE_NAMESPACE();
namespace hwyfftl {
namespace detail {
namespace HWY_NAMESPACE {

void StockhamPassF64(size_t radix, size_t l_size, size_t m_size, int sign,
                     const double* HWY_RESTRICT in, double* HWY_RESTRICT out,
                     const double* HWY_RESTRICT tw_re,
                     const double* HWY_RESTRICT tw_im) noexcept {
  StockhamPassImpl<double>(radix, l_size, m_size, sign, in, out, tw_re, tw_im);
}

const char* ActiveTargetNameF64() noexcept { return CurrentTargetName(); }

bool TargetHas16VecRegsF64() noexcept { return CurrentTargetHas16VecRegs(); }

}  // namespace HWY_NAMESPACE
}  // namespace detail
}  // namespace hwyfftl
HWY_AFTER_NAMESPACE();

#if HWY_ONCE
namespace hwyfftl {
namespace detail {

HWY_EXPORT(StockhamPassF64);
HWY_EXPORT(ActiveTargetNameF64);
HWY_EXPORT(TargetHas16VecRegsF64);

void dispatch_stockham_pass_f64(size_t radix, size_t l_size, size_t m_size,
                                int sign, const double* input, double* output,
                                const double* tw_re,
                                const double* tw_im) noexcept {
  HWY_DYNAMIC_DISPATCH(StockhamPassF64)
  (radix, l_size, m_size, sign, input, output, tw_re, tw_im);
}

const char* active_target_name_f64() noexcept {
  return HWY_DYNAMIC_DISPATCH(ActiveTargetNameF64)();
}

bool target_has_16_vec_regs_f64() noexcept {
  return HWY_DYNAMIC_DISPATCH(TargetHas16VecRegsF64)();
}

}  // namespace detail
}  // namespace hwyfftl
#endif
