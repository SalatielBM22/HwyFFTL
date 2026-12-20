#include "hwyfftl/hwyfftl.hpp"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <vector>

namespace {

template <typename T>
int RunBinary(size_t n, hwyfftl::Direction dir) {
  std::unique_ptr<hwyfftl::Plan<T>> plan;
  if (hwyfftl::Plan<T>::create(n, dir, plan) != hwyfftl::Status::Ok) {
    std::fprintf(stderr, "Plan::create failed for N=%zu\n", n);
    return EXIT_FAILURE;
  }

  std::vector<hwyfftl::Complex<T>> in(n);
  std::vector<hwyfftl::Complex<T>> out(n);
  std::vector<hwyfftl::Complex<T>> scratch(plan->scratch_complex_count());

  const size_t read_count =
      std::fread(in.data(), sizeof(hwyfftl::Complex<T>), n, stdin);
  if (read_count != n) {
    std::fprintf(stderr, "Expected %zu complex inputs, got %zu\n", n,
                 read_count);
    return EXIT_FAILURE;
  }

  if (plan->execute(in.data(), out.data(), scratch.data()) !=
      hwyfftl::Status::Ok) {
    std::fprintf(stderr, "Plan::execute failed\n");
    return EXIT_FAILURE;
  }

  if (std::fwrite(out.data(), sizeof(hwyfftl::Complex<T>), n, stdout) != n) {
    std::fprintf(stderr, "Failed writing output\n");
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc != 4) {
    std::fprintf(stderr, "Usage: %s <f32|f64> <fwd|bwd> <N>\n", argv[0]);
    return EXIT_FAILURE;
  }

  const bool is_f64 = (std::strcmp(argv[1], "f64") == 0);
  const bool is_f32 = (std::strcmp(argv[1], "f32") == 0);
  if (!is_f32 && !is_f64) {
    std::fprintf(stderr, "Invalid precision: %s\n", argv[1]);
    return EXIT_FAILURE;
  }

  const hwyfftl::Direction dir = (std::strcmp(argv[2], "bwd") == 0)
                                     ? hwyfftl::Direction::Backward
                                     : hwyfftl::Direction::Forward;
  const size_t n = static_cast<size_t>(std::strtoull(argv[3], nullptr, 10));

  return is_f64 ? RunBinary<double>(n, dir) : RunBinary<float>(n, dir);
}
