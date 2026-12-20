#!/usr/bin/env python3
"""169-bit mpmath quantized-input DFT oracle verifier for HwyFFTL."""

import argparse
import random
import struct
import subprocess
import sys

try:
    import mpmath as mp
except ImportError:
    print("ERROR: mpmath is required (pip install mpmath).", file=sys.stderr)
    sys.exit(2)


def dft_oracle_169bit(samples, direction):
    mp.mp.dps = 50  # ~169 bits of significand
    n = len(samples)
    sign = mp.mpf(-1 if direction == "fwd" else 1)
    twopi = 2 * mp.pi
    out = []
    for k in range(n):
        acc = mp.mpc(0, 0)
        for j, (xr, xi) in enumerate(samples):
            ang = sign * twopi * ((j * k) % n) / n
            w = mp.mpc(mp.cos(ang), mp.sin(ang))
            acc += mp.mpc(mp.mpf(xr), mp.mpf(xi)) * w
        out.append(acc)
    return out


def run_case(runner, precision, direction, n, rng):
    fmt = "<d" if precision == "f64" else "<f"
    stride = 8 if precision == "f64" else 4
    eps = 2.0 ** -52 if precision == "f64" else 2.0 ** -23

    raw_in = bytearray()
    quantized = []
    for _ in range(n):
        r = rng.uniform(-1.0, 1.0)
        im = rng.uniform(-1.0, 1.0)
        packed = struct.pack(fmt + fmt[1:], r, im)
        qr, qi = struct.unpack(fmt + fmt[1:], packed)
        raw_in.extend(packed)
        quantized.append((qr, qi))

    proc = subprocess.run(
        [runner, precision, direction, str(n)],
        input=bytes(raw_in),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        check=True,
    )
    if len(proc.stdout) != 2 * n * stride:
        raise RuntimeError(f"Unexpected output length {len(proc.stdout)}")

    got = [
        struct.unpack_from(fmt + fmt[1:], proc.stdout, 2 * i * stride)
        for i in range(n)
    ]
    ref = dft_oracle_169bit(quantized, direction)

    sig_sq = mp.mpf(0)
    err_sq = mp.mpf(0)
    max_abs_err = mp.mpf(0)
    max_ref_mag = mp.mpf(0)
    for (gr, gi), ref_c in zip(got, ref):
        diff = mp.mpc(mp.mpf(gr), mp.mpf(gi)) - ref_c
        d2 = abs(diff) ** 2
        s2 = abs(ref_c) ** 2
        err_sq += d2
        sig_sq += s2
        max_abs_err = max(max_abs_err, abs(diff))
        max_ref_mag = max(max_ref_mag, abs(ref_c))

    snr_db = 300.0 if err_sq == 0 else float(10 * mp.log10(sig_sq / err_sq))
    max_eps = float((max_abs_err / (max_ref_mag + mp.mpf("1e-30"))) / mp.mpf(eps))
    return snr_db, max_eps


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--runner", required=True, help="Path to hwyfftl_oracle_runner")
    parser.add_argument(
        "--sizes",
        nargs="+",
        type=int,
        default=[2, 3, 4, 5, 6, 8, 12, 15, 16, 24, 30, 32, 48, 60, 64, 96, 120, 128],
    )
    args = parser.parse_args()

    rng = random.Random(20261220)
    failed = False
    for precision, min_snr in [("f32", 120.0), ("f64", 280.0)]:
        for direction in ["fwd", "bwd"]:
            for n in args.sizes:
                snr_db, max_eps = run_case(args.runner, precision, direction, n, rng)
                ok = snr_db >= min_snr
                status = "PASS" if ok else "FAIL"
                print(
                    f"[{status}] {precision} {direction} N={n:4d} "
                    f"SNR={snr_db:6.2f} dB max_rel={max_eps:6.2f} eps"
                )
                if not ok:
                    failed = True

    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
