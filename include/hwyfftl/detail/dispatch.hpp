#ifndef HWYFFTL_DETAIL_DISPATCH_HPP_
#define HWYFFTL_DETAIL_DISPATCH_HPP_

#include <cstddef>

namespace hwyfftl {
namespace detail {

void dispatch_stockham_pass_f32(size_t radix, size_t l_size, size_t m_size,
                                int sign, const float* input, float* output,
                                const float* tw_re,
                                const float* tw_im) noexcept;

void dispatch_stockham_pass_f64(size_t radix, size_t l_size, size_t m_size,
                                int sign, const double* input, double* output,
                                const double* tw_re,
                                const double* tw_im) noexcept;

const char* active_target_name_f32() noexcept;
const char* active_target_name_f64() noexcept;

bool target_has_16_vec_regs_f32() noexcept;
bool target_has_16_vec_regs_f64() noexcept;

}  // namespace detail
}  // namespace hwyfftl

#endif  // HWYFFTL_DETAIL_DISPATCH_HPP_
