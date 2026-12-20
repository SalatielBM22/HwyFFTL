#include "hwyfftl/hwyfftl.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <vector>

namespace {

using hwyfftl::Complex;
using hwyfftl::Direction;
using hwyfftl::Plan;
using hwyfftl::Status;

constexpr long double kTwoPiLD =
    6.28318530717958647692528676655900576839433879875021L;

uint64_t NextRng(uint64_t& state) noexcept {
  state ^= state << 13;
  state ^= state >> 7;
  state ^= state << 17;
  return state;
}

template <typename T>
T UniformUnit(uint64_t& state) noexcept {
  const double u =
      static_cast<double>(NextRng(state) >> 11) * (1.0 / 9007199254740992.0);
  return static_cast<T>(2.0 * u - 1.0);
}

template <typename T>
void ReferenceDftLD(const std::vector<Complex<T>>& x, Direction dir,
                    std::vector<std::pair<long double, long double>>& out) {
  const size_t n = x.size();
  out.resize(n);
  const long double s = static_cast<long double>(static_cast<int>(dir));
  for (size_t k = 0; k < n; ++k) {
    long double sum_r = 0.0L;
    long double sum_i = 0.0L;
    for (size_t j = 0; j < n; ++j) {
      const long double angle =
          s * kTwoPiLD * static_cast<long double>((j * k) % n) /
          static_cast<long double>(n);
      const long double c = std::cos(angle);
      const long double sn = std::sin(angle);
      const long double xr = static_cast<long double>(x[j].re);
      const long double xi = static_cast<long double>(x[j].im);
      sum_r += xr * c - xi * sn;
      sum_i += xr * sn + xi * c;
    }
    out[k] = {sum_r, sum_i};
  }
}

template <typename T>
double ComputeSnrDb(
    const std::vector<Complex<T>>& got,
    const std::vector<std::pair<long double, long double>>& ref) {
  long double sig = 0.0L;
  long double err = 0.0L;
  for (size_t i = 0; i < got.size(); ++i) {
    const long double dr = static_cast<long double>(got[i].re) - ref[i].first;
    const long double di = static_cast<long double>(got[i].im) - ref[i].second;
    err += dr * dr + di * di;
    sig += ref[i].first * ref[i].first + ref[i].second * ref[i].second;
  }
  if (err == 0.0L) {
    return 300.0;
  }
  return static_cast<double>(10.0L * std::log10(sig / err));
}

template <typename T>
bool TestDirectOracleAndRoundTrip(size_t n, uint64_t& rng,
                                  double min_snr_db) {
  std::unique_ptr<Plan<T>> fwd;
  std::unique_ptr<Plan<T>> bwd;
  if (Plan<T>::create(n, Direction::Forward, fwd) != Status::Ok ||
      Plan<T>::create(n, Direction::Backward, bwd) != Status::Ok) {
    std::fprintf(stderr, "FAIL: plan create failed for N=%zu\n", n);
    return false;
  }

  std::vector<Complex<T>> x(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = {UniformUnit<T>(rng), UniformUnit<T>(rng)};
  }

  std::vector<Complex<T>> y_oop(n);
  std::vector<Complex<T>> y_ip = x;
  std::vector<Complex<T>> scratch(fwd->scratch_complex_count());

  if (fwd->execute(x.data(), y_oop.data(), scratch.data()) != Status::Ok ||
      fwd->execute(y_ip.data(), y_ip.data(), scratch.data()) != Status::Ok) {
    std::fprintf(stderr, "FAIL: forward execute failed for N=%zu\n", n);
    return false;
  }

  for (size_t i = 0; i < n; ++i) {
    if (y_oop[i].re != y_ip[i].re || y_oop[i].im != y_ip[i].im) {
      std::fprintf(stderr, "FAIL: in-place/out-of-place mismatch at N=%zu i=%zu\n",
                   n, i);
      return false;
    }
  }

  if (n <= 360) {
    std::vector<std::pair<long double, long double>> ref_f;
    ReferenceDftLD(x, Direction::Forward, ref_f);
    const double snr_f = ComputeSnrDb(y_oop, ref_f);
    if (snr_f < min_snr_db) {
      std::fprintf(stderr, "FAIL: forward SNR %.2f dB < %.2f dB (N=%zu)\n",
                   snr_f, min_snr_db, n);
      return false;
    }
  }

  long double e_time = 0.0L;
  long double e_freq = 0.0L;
  for (size_t i = 0; i < n; ++i) {
    e_time += static_cast<long double>(x[i].re) * x[i].re +
              static_cast<long double>(x[i].im) * x[i].im;
    e_freq += static_cast<long double>(y_oop[i].re) * y_oop[i].re +
              static_cast<long double>(y_oop[i].im) * y_oop[i].im;
  }
  const long double parseval_rel =
      std::abs(e_freq / static_cast<long double>(n) - e_time) /
      (e_time + 1e-30L);
  const long double max_parseval =
      (sizeof(T) == 4) ? 1e-5L : 1e-13L;
  if (parseval_rel > max_parseval) {
    std::fprintf(stderr, "FAIL: Parseval rel err %.3e at N=%zu\n",
                 static_cast<double>(parseval_rel), n);
    return false;
  }

  std::vector<Complex<T>> back(n);
  if (bwd->execute(y_oop.data(), back.data(), scratch.data()) != Status::Ok) {
    std::fprintf(stderr, "FAIL: backward execute failed for N=%zu\n", n);
    return false;
  }
  std::vector<std::pair<long double, long double>> ref_rt(n);
  for (size_t i = 0; i < n; ++i) {
    ref_rt[i] = {static_cast<long double>(x[i].re) * static_cast<long double>(n),
                 static_cast<long double>(x[i].im) * static_cast<long double>(n)};
  }
  const double snr_rt = ComputeSnrDb(back, ref_rt);
  if (snr_rt < min_snr_db - 6.0) {
    std::fprintf(stderr, "FAIL: round-trip SNR %.2f dB (N=%zu)\n", snr_rt, n);
    return false;
  }
  return true;
}

// Ergun (1995) O(N log N) algebraic checks: impulse, linearity, circular shift.
template <typename T>
bool TestErgunAlgebraic(size_t n, uint64_t& rng, double min_snr_db) {
  std::unique_ptr<Plan<T>> fwd;
  if (Plan<T>::create(n, Direction::Forward, fwd) != Status::Ok) {
    return false;
  }
  std::vector<Complex<T>> scratch(fwd->scratch_complex_count());

  std::vector<Complex<T>> imp(n, {T(0), T(0)});
  imp[0] = {T(1), T(0)};
  std::vector<Complex<T>> out_imp(n);
  fwd->execute(imp.data(), out_imp.data(), scratch.data());
  for (size_t k = 0; k < n; ++k) {
    if (std::abs(out_imp[k].re - T(1)) > T(1e-5) ||
        std::abs(out_imp[k].im) > T(1e-5)) {
      std::fprintf(stderr, "FAIL: impulse invariant N=%zu k=%zu\n", n, k);
      return false;
    }
  }

  std::vector<Complex<T>> x(n), y(n), comb(n), fx(n), fy(n), fcomb(n);
  const T alpha = static_cast<T>(0.75);
  const T beta = static_cast<T>(-0.375);
  for (size_t i = 0; i < n; ++i) {
    x[i] = {UniformUnit<T>(rng), UniformUnit<T>(rng)};
    y[i] = {UniformUnit<T>(rng), UniformUnit<T>(rng)};
    comb[i] = {alpha * x[i].re + beta * y[i].re,
               alpha * x[i].im + beta * y[i].im};
  }
  fwd->execute(x.data(), fx.data(), scratch.data());
  fwd->execute(y.data(), fy.data(), scratch.data());
  fwd->execute(comb.data(), fcomb.data(), scratch.data());

  std::vector<std::pair<long double, long double>> ref_lin(n);
  for (size_t k = 0; k < n; ++k) {
    ref_lin[k] = {static_cast<long double>(alpha) * fx[k].re +
                      static_cast<long double>(beta) * fy[k].re,
                  static_cast<long double>(alpha) * fx[k].im +
                      static_cast<long double>(beta) * fy[k].im};
  }
  if (ComputeSnrDb(fcomb, ref_lin) < min_snr_db - 6.0) {
    std::fprintf(stderr, "FAIL: linearity invariant N=%zu\n", n);
    return false;
  }

  std::vector<Complex<T>> shifted(n), fshifted(n);
  for (size_t i = 0; i < n; ++i) {
    shifted[(i + 1) % n] = x[i];
  }
  fwd->execute(shifted.data(), fshifted.data(), scratch.data());
  std::vector<std::pair<long double, long double>> ref_sh(n);
  for (size_t k = 0; k < n; ++k) {
    const long double ang =
        -kTwoPiLD * static_cast<long double>(k) / static_cast<long double>(n);
    const long double c = std::cos(ang);
    const long double sn = std::sin(ang);
    ref_sh[k] = {fx[k].re * c - fx[k].im * sn, fx[k].re * sn + fx[k].im * c};
  }
  if (ComputeSnrDb(fshifted, ref_sh) < min_snr_db - 6.0) {
    std::fprintf(stderr, "FAIL: circular-shift invariant N=%zu\n", n);
    return false;
  }
  return true;
}

bool TestErrorContracts() {
  std::unique_ptr<Plan<float>> p;
  if (Plan<float>::create(0, Direction::Forward, p) != Status::InvalidSize) {
    return false;
  }
  if (Plan<float>::create(7, Direction::Forward, p) !=
      Status::UnsupportedSize) {
    return false;
  }
  if (Plan<float>::create(16, Direction::Forward, p) != Status::Ok) {
    return false;
  }
  std::vector<Complex<float>> buf(16, {0.0f, 0.0f});
  if (p->execute(nullptr, buf.data(), buf.data()) != Status::NullPointer) {
    return false;
  }
  if (p->execute(buf.data(), buf.data(), nullptr) != Status::NullPointer) {
    return false;
  }
  return true;
}

}  // namespace

int main() {
  uint64_t rng = 0x51A7C0DECAFEBABEULL;

  std::unique_ptr<Plan<float>> probe_f32;
  std::unique_ptr<Plan<double>> probe_f64;
  Plan<float>::create(64, Direction::Forward, probe_f32);
  Plan<double>::create(64, Direction::Forward, probe_f64);
  std::printf("HwyFFTL active targets: f32=%s, f64=%s\n",
              probe_f32->active_target_name(),
              probe_f64->active_target_name());

  if (!TestErrorContracts()) {
    std::fprintf(stderr, "FAIL: error contracts\n");
    return EXIT_FAILURE;
  }

  const size_t sizes[] = {
      1,   2,   3,   4,   5,   6,   8,    9,    10,   12,  15,
      16,  18,  20,  24,  25,  27,  30,   32,   36,   40,  45,
      48,  50,  60,  64,  72,  75,  80,   90,   96,   100, 120,
      128, 144, 160, 180, 192, 240, 256,  320,  360,  512, 768,
      1000, 1024, 1536, 2048, 3072, 4096, 8192, 16384};

  for (size_t n : sizes) {
    if (!TestDirectOracleAndRoundTrip<float>(n, rng, 125.0)) {
      return EXIT_FAILURE;
    }
    if (!TestDirectOracleAndRoundTrip<double>(n, rng, 285.0)) {
      return EXIT_FAILURE;
    }
  }

  const size_t ergun_sizes[] = {64, 120, 256, 720, 1024, 4096, 15000};
  for (size_t n : ergun_sizes) {
    if (!TestErgunAlgebraic<float>(n, rng, 125.0)) {
      return EXIT_FAILURE;
    }
    if (!TestErgunAlgebraic<double>(n, rng, 285.0)) {
      return EXIT_FAILURE;
    }
  }

  std::printf("PASS: all %zu sizes + Ergun algebraic + contract tests.\n",
              sizeof(sizes) / sizeof(sizes[0]));
  return EXIT_SUCCESS;
}
