# HwyFFTL

Direct C++20 port of [`JuliaMath/FFTL.jl`](https://github.com/JuliaMath/FFTL.jl) (`648bc384`) powered by **Google Highway (`1.4.0`)** runtime dynamic dispatch (`HWY_DYNAMIC_DISPATCH`) for multi-ISA SIMD acceleration.

## Design Goals & Contracts

- **Multi-ISA Dynamic Dispatch:** Single compiled binary automatically dispatches across x86-64 (SSE4, AVX2+FMA, AVX-512), ARM64 (NEON, SVE/SVE2), RISC-V (RVV 1.0), WASM SIMD128, and scalar fallback via `hwy/foreach_target.h`.
- **SVE / RVV Sizeless-Safe Kernels:** All vector codelets operate on named `(re, im)` `hn::Vec<D>` registers without fixed-size vector arrays, ensuring full compatibility with scalable vector ISAs.
- **Hard Real-Time Execution:** Zero heap allocations during `Plan<T>::execute`, `noexcept` execution path, `-fno-exceptions -fno-rtti` compatible, and explicit caller-managed scratch buffers.
- **Numerical Rigor:** Exact mathematical specification ($X[k] = \sum_{n=0}^{N-1} x[n] e^{\mp 2\pi i n k / N}$, unnormalized), octant-anchored `double`-precision precomputed twiddles (no unstable trigonometric recurrences), no `-ffast-math`, and quantized-input 169-bit `mpmath` oracle verification.
- **ISA-Aware Register & Cache Planning:** Adapts radix selection between 16-register x86-64 (SSE4/AVX2) and 32-register targets (NEON, SVE, AVX-512, RVV) and caps radix under L1d set-conflict strides.

## Repository Layout

- `include/hwyfftl/hwyfftl.hpp` — Public C++20 API (zero Highway header exposure to consumers).
- `include/hwyfftl/detail/` — Multi-target Highway complex operations and Stockham radix kernels (`2, 3, 4, 5, 8`).
- `src/` — Split multi-target translation units (`kernels_f32.cpp`, `kernels_f64.cpp`) and ISA-aware planner (`planner.cpp`).
- `tools/gen_codelets.jl` — Julia symbolic codelet generator implementing FFTL.jl's pending-phase rotation algebra targeting Google Highway.
- `tools/hwyfftl_oracle_runner.cpp` — Binary IEEE 754 test harness for external high-precision oracles.
- `tests/test_hwyfftl.cpp` — CTest verification suite (direct `long double` DFT oracle, Ergun algebraic invariants, boundary contracts).
- `scripts/oracle_mpmath.py` — 169-bit `mpmath` (`dps=50`) quantized-input oracle verifier.
- `scripts/audit_asm.py` — Loop-scoped disassembly auditor checking multi-target symbols, inner-loop spills, and `vzeroupper` traps.

## Build & Test

```bash
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

### No-Exceptions / No-RTTI Build

```bash
cmake -S . -B build-rt -G Ninja -DCMAKE_BUILD_TYPE=Release -DHWYFFTL_NO_EXCEPTIONS=ON
cmake --build build-rt -j
ctest --test-dir build-rt --output-on-failure
```

### 169-bit Quantized-Input Oracle & Assembly Audit

```bash
python3 scripts/oracle_mpmath.py --runner ./build/hwyfftl_oracle_runner
python3 scripts/audit_asm.py --binary ./build/libhwyfftl.a
```

## Roadmap

1. **Phase 1 (Current):** Stockham autosort C2C (`f32` / `f64`), 5-smooth radices `{2, 3, 4, 5, 8}`, Highway dynamic dispatch, Julia pending-phase codelet emitter, CTest + 169-bit `mpmath` oracle + assembly audit.
2. **Phase 2:** Extended codelets (`R7`, `R9`, `R16` for 32-reg targets), looped prime kernels ($17 \le p \le 73$), and smooth×prime Cooley-Tukey + chirp-fused Bluestein for arbitrary $N$.
3. **Phase 3:** Native R2C/C2R Stockham passes, $O(\sqrt{\log n})$ R2R (DCT/DST), L1d-bounded Bailey Four-Step multi-step transforms, and single-process interleaved A/A benchmark suite.
