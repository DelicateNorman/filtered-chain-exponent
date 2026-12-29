"""Independent algebra, time-domain covariance and high-precision checks."""

import numpy as np
import mpmath as mp
import sympy as sp


def algebra():
    r = (1 + sp.I * sp.sqrt(3)) / 2
    d = sp.I * sp.sqrt(3)
    t, v, e = sp.symbols("t v e")
    R = sp.diag(r, 1 / r)
    P = sp.Matrix([[1, 1], [1 / r, r]])
    A = sp.Matrix([[-1, -1], [1, 1]]) / d
    T = sp.Matrix([[1 - e * v, -1], [1, 0]])
    assert (P * R * (sp.eye(2) + e * v * A) - T * P).applyfunc(sp.simplify).is_zero_matrix
    # Direct second Taylor coefficient from three factors in site order.
    x, y, z = sp.symbols("x y z")
    X = sp.Matrix([[x, y], [z, -x]])
    Y = X + v * A
    B = (Y**2 + X**2) / 2 - Y * (v * A + X) + v * A * X
    off = sp.simplify(B[0, 1] / v)
    g = off.subs({x: -1 / (d * (t - 1)), y: -1 / (d * (t / r**2 - 1))})
    assert sp.simplify(g - 1 / (d * (t / r + r / t - 1))) == 0
    # Touch both directions of the indexing in the martingale shift.
    for l in range(-10, 11):
        series = sum(t**-j for j in range(1, l + 1)) if l > 0 else -sum(t**j for j in range(-l))
        assert sp.simplify(1 + (1 - t) * series - t**(-l)) == 0
    print("Transfer, second coefficient and 21 shifts checked")


def real_space(n, radius):
    # Invert the original two entries of X. Contract innovation indices
    # in the time domain instead of integrating the final symbol.
    k = np.pi / 3
    omega = np.fft.fftfreq(n) * (2 * np.pi)
    t = (abs(omega) - k) * 6 / np.pi
    inside = abs(t) < 1
    F = np.zeros(n)
    F[inside] = np.exp(1 - 1 / (1 - t[inside] ** 2))
    d = 2j * np.sin(k)
    def inverse(response):
        return np.fft.fftshift(np.fft.ifft(response))[n//2-radius:n//2+radius+1]

    def solve(phase):
        g = np.zeros(n, complex)
        g[inside] = -F[inside] / (d * np.expm1(1j * (omega[inside] - phase)))
        return inverse(g)

    h = inverse(F)
    w = (solve(0) - solve(2 * k)) / d
    pairing = np.correlate(h, h, "full") * np.correlate(w, w, "full")
    pairing += np.correlate(h, w, "full") * np.correlate(w, h, "full")
    order = np.arange(-2 * radius, 2 * radius + 1)
    value = np.dot(pairing, np.exp(-2j * k * order)) / 2
    reverse = np.dot(pairing, np.exp(2j * k * order)) / 2
    print("Time-domain covariance", n, radius, value.real, "opposite frequency", reverse.real)
    return value, reverse


def independent():
    mp.mp.dps = 72
    k = mp.pi / 3
    # Integrate the unsimplified difference of two resolvents.
    def f(u):
        if abs(u) >= 1:
            return mp.mpf(0)
        omega = k + k * u / 2
        g = (1 / mp.expm1(1j * omega) - 1 / mp.expm1(1j * (omega - 2 * k))) / 3
        return mp.exp(4 - 4 / (1 - u**2)) * abs(g)**2 / 12
    result = mp.quad(f, [-1, mp.mpf("-.8"), 0, mp.mpf(".8"), 1])
    print("Independent integral", mp.nstr(result, 48))
    return result


if __name__ == "__main__":
    algebra()
    ref = independent()
    assert mp.mpf("0.022288361236347016663240") < ref < mp.mpf("0.022288361236347016663241")
    for n, radius in [(4096, 128), (8192, 512), (16384, 1024)]:
        val, wrong = real_space(n, radius)
        assert abs(val - float(ref)) < (1e-7 if radius == 128 else 1e-13)
        assert abs(wrong - float(ref)) > 0.005
