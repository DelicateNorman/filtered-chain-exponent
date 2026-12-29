"""Diagnostic physical-site products. No limit or confidence claim."""
import numpy as np
from scipy.signal import fftconvolve


def probe(epsilon, seed, samples=512, radius=256):
    rng = np.random.default_rng(seed)
    k = np.pi / 3
    r = np.exp(1j * k)
    n = round(epsilon ** -4)
    q = np.fft.fftfreq(8192) * 2 * np.pi
    t = 6 * (abs(q) - k) / np.pi
    mask = abs(t) < 1
    f = np.zeros(len(q))
    f[mask] = np.exp(1 - 1 / (1 - t[mask] ** 2))
    h = np.fft.fftshift(np.fft.ifft(f)).real[4096-radius:4097+radius]
    gain = []
    for _ in range(samples // 64):
        coin = rng.integers(6, size=(n + 2 * radius, 64))
        x = np.where(coin < 2, 2 * coin - 1, 0) * np.sqrt(3)
        potential = fftconvolve(x, h[:, None], mode="valid", axes=0)
        last = np.full(64, np.conj(r))
        now = np.ones(64, complex)
        for v in potential:
            last, now = now, (1 - epsilon * v) * now - last
        a = (r * now - last) / (r - r.conjugate())
        b = (last - now / r) / (r - r.conjugate())
        if max(abs(abs(a)**2 - abs(b)**2 - 1)) > 1e-9:
            raise RuntimeError("flux test failed")
        gain.extend(np.log(abs(a)) / (n * epsilon**4))
    print("epsilon", epsilon, "N", n, "mean", round(np.mean(gain), 7),
          "sample sd", round(np.std(gain, ddof=1), 7))


if __name__ == "__main__":
    for i, e in enumerate([0.20, 0.15, 0.10, 0.08]):
        probe(e, 29120 + i)
