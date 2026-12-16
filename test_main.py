"""Local tests for main.py: public examples, brute-force small values,
known large values, and worst-case timing.  Run: python3 test_main.py
(Uses only the standard library; not part of the graded entry path.)"""

import os
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import main as entry


def sigma_bruteforce(n):
    return sum(d for d in range(1, n + 1) if n % d == 0)


def run_entry(xs):
    """Run main.py the way the grader does (file IO via env dirs)."""
    with tempfile.TemporaryDirectory() as td:
        in_dir = os.path.join(td, "input")
        out_dir = os.path.join(td, "output")
        os.mkdir(in_dir)
        os.mkdir(out_dir)
        with open(os.path.join(in_dir, "case.in"), "w") as fh:
            fh.write(str(len(xs)) + "\n" + "\n".join(map(str, xs)) + "\n")
        env = dict(os.environ, MAKEFUN_INPUT_DIR=in_dir,
                   MAKEFUN_OUTPUT_DIR=out_dir)
        start = time.perf_counter()
        subprocess.run([sys.executable, "-P", "-s",
                        os.path.join(os.path.dirname(
                            os.path.abspath(__file__)), "main.py")],
                       env=env, check=True)
        elapsed = time.perf_counter() - start
        with open(os.path.join(out_dir, "case.out")) as fh:
            return [int(line) for line in fh.read().split()], elapsed


def test_small():
    xs = list(range(2, 2000))
    got = entry._sigma_all(xs)
    want = [sigma_bruteforce(x) for x in xs]
    assert got == want
    print("small 2..1999 brute force: ok")


def test_known():
    cases = {
        2: 3,
        12: 28,
        999999937: 999999938,
        1000000016000000063: 1000000018000000080,   # 1000000007 * 1000000009
        1 << 61: (1 << 62) - 1,
        720720: 3249792,
        (1 << 62) - 1: 6148914702689763328,
        561: 864,                                    # Carmichael 3*11*17
        2047: 2160,                                  # 23*89, spsp base 2
        3215031751: 152 * 752 * 28352,               # 151*751*28351
        341550071728321: None,                       # spsp to first 7 primes
        4294967297: 4294967298 + 641 + 6700417,      # 641 * 6700417
        2789 * 1277: (2789 + 1) * (1277 + 1),        # rho x^2+1 trap
        (2147483647) ** 2: 1 + 2147483647 + 2147483647 ** 2,
        3 ** 39: (3 ** 40 - 1) // 2,
        (1 << 62) - 57: (1 << 62) - 56,              # largest prime < 2^62
    }
    xs = list(cases)
    got = entry._sigma_all(xs)
    for x, g in zip(xs, got):
        if cases[x] is not None:
            assert g == cases[x], (x, g, cases[x])
    print("known large values: ok")


def test_examples():
    kit = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..",
                       "divsprint-01-kit",
                       "u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3-kit",
                       "examples")
    if not os.path.isdir(kit):
        print("examples: kit not present, skipped")
        return
    for name in sorted(os.listdir(os.path.join(kit, "input"))):
        with open(os.path.join(kit, "input", name)) as fh:
            nums = list(map(int, fh.read().split()))
        with open(os.path.join(kit, "reference",
                               name[:-3] + ".out")) as fh:
            want = [int(v) for v in fh.read().split()]
        got, elapsed = run_entry(nums[1:1 + nums[0]])
        assert got == want, name
        print(f"example {name}: ok in {elapsed * 1000:.0f} ms (wall, incl. start)")


def prev_prime(x):
    if x % 2 == 0:
        x -= 1
    while not entry._is_prime(x):
        x -= 2
    return x


def test_worst_case():
    # 7 hard semiprimes (both factors near 2^31) + 121 large primes:
    # at the stated hidden-test hardness bound, in one 128-number case.
    primes = []
    x = (1 << 31) - 1
    for i in range(14):
        primes.append(prev_prime(x - i * 1000003))
    hard = [primes[i] * primes[i + 1] for i in range(0, 14, 2)]
    big_primes = [prev_prime((1 << 62) - 57 - i * 1000003) for i in range(121)]
    xs = hard + big_primes
    got, elapsed = run_entry(xs)
    for (p, q), g in zip(zip(primes[::2], primes[1::2]), got):
        assert g == (p + 1) * (q + 1)
    for p, g in zip(big_primes, got[7:]):
        assert g == p + 1
    print(f"worst case 7 hard semiprimes + 121 primes: ok in "
          f"{elapsed * 1000:.0f} ms (wall, incl. start)")


if __name__ == "__main__":
    test_small()
    test_known()
    test_examples()
    test_worst_case()
    print("all tests passed")
