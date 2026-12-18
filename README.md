# makefun-crack-128

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/RealOverGrow/makefun-crack-128/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/RealOverGrow/makefun-crack-128/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Primorial-GCD strip, exact Miller-Rabin, Fermat and Pollard p-1 probes, then CRT-packed Pollard-Brent rho: factor up to 128 integers below 2^62 into sorted primes, pure Python stdlib, least CPU time wins.

`main.py` reads `/input/<id>.in` (first line N, then N integers) and writes `/output/<id>.out` (one line per number, prime factors in non-decreasing order separated by single spaces).

How it works, in order per number: one gcd against the primorial of primes up to 1000 strips every small factor; deterministic Miller-Rabin (tiered base sets, exact below 2^64) settles primes including strong pseudoprimes; a 512-step Fermat probe catches squares and close-factor semiprimes; a Pollard p-1 stage-1 probe (bound 5000) runs through C-speed built-in `pow()`; the hard composites that remain go to Pollard-Brent rho in half-advance form with batched gcd, packed four lanes at a time modulo their product via CRT so one Python step advances four walks, shrinking the pack as lanes solve. Seeds are deterministic, so repeated runs write identical bytes.

Verified locally against brute-force factorisation (small ranges, constructed semiprimes/primes/prime powers/strong pseudoprimes/duplicates/shared-factor groups) and the public sample, in a read-only sandbox copy asserting the `.out` file under the output directory.

## Run it

```sh
python3 main.py
```

(with the case at `/input/<id>.in`; the answer lands at `/output/<id>.out`. `INPUT_DIR`/`OUTPUT_DIR` environment overrides exist for local tests.)

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
