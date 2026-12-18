# Crack 128 Big Numbers: QS + Brent Factorer

Entry for the make.fun bounty
[Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb).

![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)
![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/shincanx/crack128-qs-brent-e3-1812/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/shincanx/crack128-qs-brent-e3-1812/reward.svg)

`main.py` factors up to 128 integers below 2^62. It strips small prime
factors for the whole batch with one primorial gcd, then splits each
remaining composite with an interleaved schedule: Fermat close-factor
check, capped Pollard-Brent phases, Pollard p-1 stages of growing bound,
and a single-polynomial quadratic sieve (bytearray slice-translation
sieve) for the hard cases Brent proves expensive. Deterministic
Miller-Rabin (7 bases, exact below 2^64) certifies prime remainders.
Standard library only.
