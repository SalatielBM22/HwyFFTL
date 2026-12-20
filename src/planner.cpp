#include "hwyfftl/hwyfftl.hpp"

#include <cmath>
#include <cstring>
#include <new>
#include <utility>

#include "hwy/aligned_allocator.h"
#include "hwyfftl/detail/dispatch.hpp"

namespace hwyfftl {
namespace {

constexpr double kTwoPi =
    6.28318530717958647692528676655900576839433879875021;
constexpr double kInvSqrt2 =
    0.70710678118654752440084436210484903928483593768847;

// Octant-anchored unit-circle evaluation in double precision (Schatzman 1996).
void ExactTwiddle(size_t numer, size_t denom, int sign, double& re,
                  double& im) noexcept {
  const size_t k = numer % denom;
  if (k == 0) {
    re = 1.0;
    im = 0.0;
    return;
  }
  if ((8 * k) % denom == 0) {
    const size_t oct = (8 * k) / denom;
    static constexpr double kOctRe[8] = {
        1.0, kInvSqrt2, 0.0, -kInvSqrt2, -1.0, -kInvSqrt2, 0.0, kInvSqrt2};
    static constexpr double kOctIm[8] = {
        0.0, kInvSqrt2, 1.0, kInvSqrt2, 0.0, -kInvSqrt2, -1.0, -kInvSqrt2};
    re = kOctRe[oct & 7];
    im = (sign < 0) ? -kOctIm[oct & 7] : kOctIm[oct & 7];
    return;
  }
  const double angle =
      static_cast<double>(sign) * kTwoPi *
      (static_cast<double>(k) / static_cast<double>(denom));
  re = std::cos(angle);
  im = std::sin(angle);
}

template <typename T>
bool TargetHas16VecRegs() noexcept {
  if constexpr (std::is_same_v<T, float>) {
    return detail::target_has_16_vec_regs_f32();
  } else {
    return detail::target_has_16_vec_regs_f64();
  }
}

template <typename T>
const char* ActiveTargetName() noexcept {
  if constexpr (std::is_same_v<T, float>) {
    return detail::active_target_name_f32();
  } else {
    return detail::active_target_name_f64();
  }
}

template <typename T>
void DispatchPass(const Stage& st, int sign, const T* in, T* out,
                  const T* tw_re, const T* tw_im) noexcept {
  if constexpr (std::is_same_v<T, float>) {
    detail::dispatch_stockham_pass_f32(st.radix, st.l_size, st.m_size, sign,
                                       in, out, tw_re, tw_im);
  } else {
    detail::dispatch_stockham_pass_f64(st.radix, st.l_size, st.m_size, sign,
                                       in, out, tw_re, tw_im);
  }
}

// Factors 5-smooth N into Stockham stages respecting ISA register pressure
// (avoiding Radix-8 spills on 16-reg x86-64 SSE4/AVX2) and L1d conflict bounds.
template <typename T>
Status Factor5Smooth(size_t n, Stage (&stages)[kMaxStages],
                     size_t& num_stages, size_t& total_twiddles) noexcept {
  num_stages = 0;
  total_twiddles = 0;
  if (n == 1) {
    return Status::Ok;
  }

  const bool compact_regs = TargetHas16VecRegs<T>();
  size_t radices[kMaxStages];
  size_t count = 0;
  size_t rem = n;

  // Peel larger radices first so early stages rapidly reach SIMD vector width.
  while (rem > 1) {
    if (count >= kMaxStages) {
      return Status::UnsupportedSize;
    }
    const size_t arm_bytes_8 = (rem / 8) * 2 * sizeof(T);
    const bool l1_conflict_8 = (arm_bytes_8 >= 4096) && (arm_bytes_8 % 4096 == 0);

    if (!compact_regs && (rem % 8 == 0) && !l1_conflict_8) {
      radices[count++] = 8;
      rem /= 8;
    } else if (rem % 4 == 0) {
      radices[count++] = 4;
      rem /= 4;
    } else if (rem % 5 == 0) {
      radices[count++] = 5;
      rem /= 5;
    } else if (rem % 3 == 0) {
      radices[count++] = 3;
      rem /= 3;
    } else if (rem % 2 == 0) {
      radices[count++] = 2;
      rem /= 2;
    } else {
      return Status::UnsupportedSize;
    }
  }

  size_t l_size = 1;
  for (size_t i = 0; i < count; ++i) {
    const size_t r = radices[i];
    const size_t m_size = n / (r * l_size);
    const size_t tw_count = (l_size > 1) ? (r - 1) * l_size : 0;
    stages[i] = Stage{r, l_size, m_size, total_twiddles};
    total_twiddles += tw_count;
    l_size *= r;
  }
  num_stages = count;
  return Status::Ok;
}

}  // namespace

template <typename T>
struct Plan<T>::Impl {
  size_t n = 0;
  Direction dir = Direction::Forward;
  size_t num_stages = 0;
  Stage stages[kMaxStages] = {};
  hwy::AlignedFreeUniquePtr<T[]> tw_re;
  hwy::AlignedFreeUniquePtr<T[]> tw_im;
};

template <typename T>
Plan<T>::Plan(std::unique_ptr<Impl> impl) noexcept : impl_(std::move(impl)) {}

template <typename T>
Plan<T>::~Plan() noexcept = default;

template <typename T>
Plan<T>::Plan(Plan&&) noexcept = default;

template <typename T>
Plan<T>& Plan<T>::operator=(Plan&&) noexcept = default;

template <typename T>
Status Plan<T>::create(size_t n, Direction dir,
                       std::unique_ptr<Plan<T>>& out) noexcept {
  out.reset();
  if (n == 0 || n > kMaxFftSize) {
    return Status::InvalidSize;
  }

  std::unique_ptr<Impl> impl(new (std::nothrow) Impl());
  if (!impl) {
    return Status::AllocationFailed;
  }

  size_t total_twiddles = 0;
  const Status st =
      Factor5Smooth<T>(n, impl->stages, impl->num_stages, total_twiddles);
  if (st != Status::Ok) {
    return st;
  }

  impl->n = n;
  impl->dir = dir;

  if (total_twiddles > 0) {
    impl->tw_re = hwy::AllocateAligned<T>(total_twiddles);
    impl->tw_im = hwy::AllocateAligned<T>(total_twiddles);
    if (!impl->tw_re || !impl->tw_im) {
      return Status::AllocationFailed;
    }

    const int sign = static_cast<int>(dir);
    for (size_t i = 0; i < impl->num_stages; ++i) {
      const Stage& s = impl->stages[i];
      if (s.l_size == 1) {
        continue;
      }
      const size_t denom = s.radix * s.l_size;
      for (size_t q = 1; q < s.radix; ++q) {
        const size_t base = s.twiddle_offset + (q - 1) * s.l_size;
        for (size_t l = 0; l < s.l_size; ++l) {
          double re = 0.0;
          double im = 0.0;
          ExactTwiddle(q * l, denom, sign, re, im);
          impl->tw_re[base + l] = static_cast<T>(re);
          impl->tw_im[base + l] = static_cast<T>(im);
        }
      }
    }
  }

  std::unique_ptr<Plan<T>> plan(new (std::nothrow) Plan<T>(std::move(impl)));
  if (!plan) {
    return Status::AllocationFailed;
  }
  out = std::move(plan);
  return Status::Ok;
}

template <typename T>
size_t Plan<T>::size() const noexcept {
  return impl_ ? impl_->n : 0;
}

template <typename T>
Direction Plan<T>::direction() const noexcept {
  return impl_ ? impl_->dir : Direction::Forward;
}

template <typename T>
size_t Plan<T>::scratch_complex_count() const noexcept {
  if (!impl_ || impl_->n <= 1) {
    return 0;
  }
  return impl_->n;
}

template <typename T>
size_t Plan<T>::stage_count() const noexcept {
  return impl_ ? impl_->num_stages : 0;
}

template <typename T>
Stage Plan<T>::stage(size_t index) const noexcept {
  if (!impl_ || index >= impl_->num_stages) {
    return Stage{0, 0, 0, 0};
  }
  return impl_->stages[index];
}

template <typename T>
const char* Plan<T>::active_target_name() const noexcept {
  return ActiveTargetName<T>();
}

template <typename T>
Status Plan<T>::execute(const Complex<T>* input, Complex<T>* output,
                        Complex<T>* scratch) const noexcept {
  if (!impl_ || !input || !output) {
    return Status::NullPointer;
  }
  const size_t n = impl_->n;
  if (n == 1) {
    if (input != output) {
      output[0] = input[0];
    }
    return Status::Ok;
  }

  const size_t k = impl_->num_stages;
  const bool in_place = (input == output);
  const bool needs_scratch = in_place || (k > 1);
  if (needs_scratch && !scratch) {
    return Status::NullPointer;
  }

  const T* in_ptr = reinterpret_cast<const T*>(input);
  T* out_ptr = reinterpret_cast<T*>(output);
  T* scr_ptr = reinterpret_cast<T*>(scratch);
  const int sign = static_cast<int>(impl_->dir);
  const T* tw_re_base = impl_->tw_re.get();
  const T* tw_im_base = impl_->tw_im.get();

  // Match ping-pong parity so out-of-place and even-stage in-place write
  // directly into output with zero trailing memcpy.
  T* cur_dst = (!in_place && (k % 2 == 1)) ? out_ptr : scr_ptr;
  const T* cur_src = in_ptr;

  for (size_t i = 0; i < k; ++i) {
    const Stage& st = impl_->stages[i];
    const T* tw_re = (st.l_size > 1) ? (tw_re_base + st.twiddle_offset) : nullptr;
    const T* tw_im = (st.l_size > 1) ? (tw_im_base + st.twiddle_offset) : nullptr;
    DispatchPass<T>(st, sign, cur_src, cur_dst, tw_re, tw_im);
    cur_src = cur_dst;
    cur_dst = (cur_dst == out_ptr) ? scr_ptr : out_ptr;
  }

  if (cur_src != out_ptr) {
    std::memcpy(out_ptr, cur_src, n * sizeof(Complex<T>));
  }
  return Status::Ok;
}

template class Plan<float>;
template class Plan<double>;

}  // namespace hwyfftl
