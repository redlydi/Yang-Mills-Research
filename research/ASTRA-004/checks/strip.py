"""Finite discrete transfer diagnostics for LINE.md. No sampling of Yang--Mills fields."""
import numpy as np


def norm(matrix, index):
    return np.linalg.norm(np.linalg.svd(matrix, compute_uv=False), ord=index)


def power(matrix, index):
    return np.linalg.matrix_power(matrix, index)


def check(seed=20261228):
    rng = np.random.default_rng(seed)
    count = 0
    worst = 0.0
    for n in (2, 5, 11):
        for trial in range(10):
            # Positive spectrum, strictly positive entries and nearly reducible examples.
            z = rng.random((n, n))
            t = np.eye(n) + (z @ z.T) * 10 ** (-trial / 2)
            t /= np.linalg.eigvalsh(t)[-1]
            for length, lag in [(3, 1), (6, 2), (6, 4), (7, 5)]:
                c = (length - lag) // 2
                h = power(t, length)
                # A non-time-reversal-symmetric function of two adjacent coordinates.
                x = rng.uniform(-1, 1, (n, n))
                b = (x * t) @ power(t, length - 1)
                derivative = power(t, c) @ b @ power(t, c + lag)
                derivative -= power(t, c + lag) @ b @ power(t, c)
                w, v = np.linalg.eigh(t)
                w = w ** length
                m = np.empty((n, n))
                a = lag / length
                for i, wi in enumerate(w):
                    for j, wj in enumerate(w):
                        r = (np.log(wi) - np.log(wj)) * 0.5
                        m[i, j] = a if r == 0 else np.sinh(a*r)/np.sinh(r)
                assert np.linalg.eigvalsh(m)[0] > -1e-10
                d = v @ (m * (v.T @ b @ v)) @ v.T
                assert np.linalg.norm(d @ h - h @ d - derivative) < 1e-10
                for p in (2, 4, 12):
                    assert norm(d, 2*p) <= a * norm(b, 2*p) + 1e-10
                    u = rng.uniform(0.005, 1)
                    k = power(t, c) @ (np.exp(u*x) * t) @ power(t, lag-1)
                    k = k @ (np.exp(-u*x) * t) @ power(t, 2*length-c-lag-1)
                    ratio = (norm(k, p) / norm(h, 2*p)**2 - 1) / u**2
                    assert ratio <= 20 + 1e-8
                    worst = max(worst, ratio)
                    count += 1
    print(f"{count} checks passed. Largest sampled quadratic coefficient: {worst:.6g}")


if __name__ == "__main__":
    check()
