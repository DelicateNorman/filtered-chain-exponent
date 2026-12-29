"""Validate a narrow enclosure for the proposed fourth-order coefficient."""
from flint import acb, arb, ctx
from functools import lru_cache
import re
import sys


@lru_cache(maxsize=1)
def bounds():
    ctx.prec = 192
    cut = arb(31) / 32

    def integrand(z, analytic):
        gap = 1 - z * z
        den = 2 * (arb.pi() * z / 6).cos() - 1
        if not (gap.real > 0 and den.real > 0):
            return acb("nan")
        return (4 - 4 / gap).exp() / (18 * den * den)

    tol = arb(2) ** -113
    main = acb.integral(integrand, 0, cut, abs_tol=tol, rel_tol=tol)
    tail = (1 - cut) * (4 - 4 / (1 - cut * cut)).exp() / (
        18 * (arb(3).sqrt() - 1) ** 2
    )
    if not (main.imag.contains(0) and main.real > 0 and 0 < tail < arb("1e-27")):
        raise ArithmeticError("inconclusive quadrature")
    return main.real, main.real + tail


def accepts(left, right):
    if any(type(a) is not str or not re.fullmatch(r"0\.[0-9]{24}", a) for a in (left, right)):
        return False
    lo, hi = bounds()
    a, b = arb(left), arb(right)
    return bool(a < lo and hi < b and b - a < arb("2e-24"))


if __name__ == "__main__":
    low, high = "0.022288361236347016663240", "0.022288361236347016663241"
    args = sys.argv[1:] or [low, high]
    if len(args) != 2 or not accepts(*args):
        raise SystemExit("rejected")
    print("Accepted", *args)
    bad = [
        (low, low), (high, high), (high, low), (0, high),
        (low, "nan"), (low, high + "0"), (low, "0.022288361236347016663243"),
        ("0.044576722472694033326481", "0.044576722472694033326482"),
    ]
    if any(accepts(a, b) for a, b in bad):
        raise ArithmeticError("accepted a bad interval")
    print(len(bad), "negative controls rejected")
