#!/usr/bin/env python3
"""Loop-scoped disassembly auditor for HwyFFTL multi-target Highway kernels."""

import argparse
import re
import shutil
import subprocess
import sys

SYMBOL_RE = re.compile(r"^[0-9a-fA-F]+\s+<(.+)>:$")
INSN_RE = re.compile(r"^\s*([0-9a-fA-F]+):\s+(?:[0-9a-fA-F]{2}\s+)+\s*(.*)$")
BRANCH_TARGET_RE = re.compile(r"\b([0-9a-fA-F]+)\s+<")

X86_SPILL_RE = re.compile(
    r"\b(?:v?mova?u?[ps]s|v?mova?u?[ps]d|v?movdqu|v?movdqa)\b.*\b(?:rsp|rbp)\b"
)
ARM64_SPILL_RE = re.compile(r"\b(?:str|stp|ldr|ldp)\s+q\d+.*\[sp")


def pick_objdump():
    for candidate in ("llvm-objdump", "objdump"):
        path = shutil.which(candidate)
        if path:
            return path
    return None


def audit_symbol(name, insns):
    loops = []
    for addr, text in insns:
        mnemonic = text.split()[0] if text.split() else ""
        if mnemonic.startswith(("j", "b.", "cb", "tb")):
            m = BRANCH_TARGET_RE.search(text)
            if m:
                target = int(m.group(1), 16)
                if target < addr:
                    loops.append((target, addr))

    def in_loop(addr):
        return any(lo <= addr <= hi for lo, hi in loops)

    loop_spills = 0
    loop_vzu = 0
    for addr, text in insns:
        if not in_loop(addr):
            continue
        if "vzeroupper" in text:
            loop_vzu += 1
        if X86_SPILL_RE.search(text) or ARM64_SPILL_RE.search(text):
            loop_spills += 1

    return len(loops), loop_spills, loop_vzu


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary", required=True, help="Path to libhwyfftl.a or test binary")
    parser.add_argument("--max-loop-vzu", type=int, default=0)
    args = parser.parse_args()

    tool = pick_objdump()
    if not tool:
        print("ERROR: neither llvm-objdump nor objdump found in PATH.", file=sys.stderr)
        sys.exit(2)

    cmd = [tool, "-d", "-C", args.binary]
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=True)

    current_sym = None
    current_insns = []
    symbols = {}

    for line in proc.stdout.splitlines():
        sm = SYMBOL_RE.match(line)
        if sm:
            if current_sym and "StockhamPass" in current_sym:
                symbols[current_sym] = current_insns
            current_sym = sm.group(1)
            current_insns = []
            continue
        if current_sym and "StockhamPass" in current_sym:
            im = INSN_RE.match(line)
            if im:
                current_insns.append((int(im.group(1), 16), im.group(2).strip()))

    if current_sym and "StockhamPass" in current_sym:
        symbols[current_sym] = current_insns

    if not symbols:
        print("FAIL: no Highway StockhamPass symbols discovered.", file=sys.stderr)
        sys.exit(1)

    failed = False
    print(f"Auditing {len(symbols)} Highway StockhamPass multi-target symbols using {tool}:")
    for sym, insns in sorted(symbols.items()):
        n_loops, spills, vzu = audit_symbol(sym, insns)
        status = "PASS" if vzu <= args.max_loop_vzu else "FAIL"
        print(f"  [{status}] loops={n_loops:2d} loop_spills={spills:3d} loop_vzu={vzu:2d}  {sym}")
        if vzu > args.max_loop_vzu:
            failed = True

    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
