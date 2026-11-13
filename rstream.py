"""R's default random-number generator (Mersenne Twister) in plain NumPy: the same numbers as
`set.seed(seed); runif(n)` in R, without R.

R seeds the Mersenne Twister state by scrambling the integer seed with a linear congruential
generator, then draws 32-bit words and scales them by 2**-32 (kept strictly inside (0, 1)).
"""
import numpy as np


def runif(seed, n):
    s = np.uint32(seed)
    with np.errstate(over="ignore"):
        for _ in range(50):                       # initial scrambling
            s = np.uint32(69069) * s + np.uint32(1)
        state = np.empty(625, dtype=np.uint32)
        for j in range(625):
            s = np.uint32(69069) * s + np.uint32(1)
            state[j] = s
    rs = np.random.RandomState()
    rs.set_state(("MT19937", state[1:], 624))     # state[0] is R's position word, reset to 624
    words = rs.randint(0, 2**32, size=n, dtype=np.uint32).astype(np.float64)
    u = words * 2.3283064365386963e-10
    u[u <= 0.0] = 0.5 * 2.328306437080797e-10     # R's fixup() keeps the value inside (0, 1)
    u[1.0 - u <= 0.0] = 1.0 - 0.5 * 2.328306437080797e-10
    return u
