# makefun-divisor-sum

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/Normal520/makefun-divisor-sum/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/Normal520/makefun-divisor-sum/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Exact divisor-sum solver σ(X) for up to 128 values of X < 2⁶² per test, in pure-stdlib Python. Small factors are stripped first, prime remainders are recognised with deterministic Miller–Rabin for < 2⁶⁴, perfect squares short-circuit via `isqrt`, and hard semiprimes fall to Pollard–Brent rho with batched gcd. σ is then computed from the prime factorisation, with duplicate inputs cached.

## Run it

```sh
python3 main.py
```

Input: first line `N`, then `N` lines each holding one `X`. Output: one line per `X` with the exact sum of its positive divisors. Under the grader it reads `/input/<id>.in` and writes `/output/<id>.out` (overridable via `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR`); otherwise it uses stdin/stdout.

---
<sub>Entered on [make.fun](https://make.fun/?ref=02p3hej7&utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
