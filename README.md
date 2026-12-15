# crack-128-factorer-20261215

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/taufan98/crack-128-factorer-20261215/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/taufan98/crack-128-factorer-20261215/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

**Crack 128 Big Numbers: Fastest Python Factorer** — prime-factors batches of up to 128 integers below 2^62 in pure Python (standard library only), least CPU time wins. Small factors are stripped by one gcd against the primorial of the primes below 1000, squares split with `isqrt`, primality is deterministic Miller-Rabin (tiered first-prime bases below their proven thresholds, the seven known bases below 2^64 above them), and the remaining composites are factored six at a time by a single Pollard-Brent rho sequence run modulo their product (CRT packing), with a checkpointed Pollard p-1 attempt for groups still unsplit deep into rho.

## Run it

```sh
python3 main.py
```

Reads `/input/<id>.in` (line 1: N, then N integers) and writes each number's prime factors in non-decreasing order, space separated, one line per number, to `/output/<id>.out`. With no `/input` directory it reads stdin and writes stdout instead, so the public sample can be piped through it.

---

<sub>Entered on [make.fun](https://make.fun/?ref=tv86zvxh&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
