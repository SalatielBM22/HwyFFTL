#ifndef HWYFFTL_HWYFFTL_HPP_
#define HWYFFTL_HWYFFTL_HPP_

#include <cstddef>
#include <cstdint>
#include <memory>
#include <type_traits>

namespace hwyfftl {

enum class Status : int32_t {
  Ok = 0,
  InvalidSize = 1,
  UnsupportedSize = 2,
  NullPointer = 3,
  AllocationFailed = 4,
};

enum class Direction : int32_t {
  Forward = -1,
  Backward = 1,
};

template <typename T>
struct Complex {
  static_assert(std::is_same_v<T, float> || std::is_same_v<T, double>,
                "hwyfftl::Complex only supports float and double");
  T re;
  T im;
};

static_assert(sizeof(Complex<float>) == 2 * sizeof(float));
static_assert(sizeof(Complex<double>) == 2 * sizeof(double));
static_assert(std::is_trivially_copyable_v<Complex<float>>);
static_assert(std::is_trivially_copyable_v<Complex<double>>);

struct Stage {
  size_t radix;
  size_t l_size;
  size_t m_size;
  size_t twiddle_offset;
};

inline constexpr size_t kMaxStages = 64;
inline constexpr size_t kMaxFftSize = size_t{1} << 28;

// Unnormalized 1D C2C FFT plan:
//   X[k] = sum_{n=0}^{N-1} x[n] * exp(direction * 2*pi*i*n*k / N)
// Plan creation allocates aligned twiddle tables once; execute() performs zero
// heap allocations and never throws.
template <typename T>
class Plan {
 public:
  static_assert(std::is_same_v<T, float> || std::is_same_v<T, double>,
                "hwyfftl::Plan only supports float and double");

  ~Plan() noexcept;

  Plan(const Plan&) = delete;
  Plan& operator=(const Plan&) = delete;
  Plan(Plan&&) noexcept;
  Plan& operator=(Plan&&) noexcept;

  static Status create(size_t n, Direction dir,
                       std::unique_ptr<Plan<T>>& out) noexcept;

  size_t size() const noexcept;
  Direction direction() const noexcept;
  size_t scratch_complex_count() const noexcept;
  size_t stage_count() const noexcept;
  Stage stage(size_t index) const noexcept;
  const char* active_target_name() const noexcept;

  // Supports both out-of-place (input != output) and in-place (input == output).
  // When scratch_complex_count() > 0, scratch must point to at least
  // scratch_complex_count() non-overlapping Complex<T> elements.
  Status execute(const Complex<T>* input, Complex<T>* output,
                 Complex<T>* scratch) const noexcept;

 private:
  struct Impl;
  explicit Plan(std::unique_ptr<Impl> impl) noexcept;
  std::unique_ptr<Impl> impl_;
};

extern template class Plan<float>;
extern template class Plan<double>;

}  // namespace hwyfftl

#endif  // HWYFFTL_HWYFFTL_HPP_
