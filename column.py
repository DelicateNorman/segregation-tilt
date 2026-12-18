"""Direct finite-column illustration; no limit is inferred from these trajectories."""

import numpy as np
from response import masks


def steady(n, m, c, s, d, u, lam):
    X = masks(n, m)
    D = len(X)
    height = X @ np.arange(n)
    states = {tuple(x): i for i, x in enumerate(X)}
    p = -np.expm1(-lam / n)
    root = np.sqrt(1 - p)
    G = u**height
    phase = np.outer(G, G.conj())
    layers = []
    for parity in (0, 1):
        for j in range(parity, n - 1, 2):
            high = np.nonzero((X[:, j] == 0) & (X[:, j + 1] == 1))[0]
            low = []
            for k in high:
                x = X[k].copy()
                x[j : j + 2] = [1, 0]
                low.append(states[tuple(x)])
            layers.append((np.array(low), high))
    # All site dephasings within one matching commute with the jump on that matching.
    factors = np.ones((D, D))
    for i in range(n):
        factors *= np.where(X[:, i, None] != X[None, :, i], d, 1.0)
    odd = np.ones((D, D))
    for i in range(1, n - 1):
        odd *= np.where(X[:, i, None] != X[None, :, i], d, 1.0)
    assert n % 2 == 0

    def step(R):
        A = R.copy()
        for k, (low, high) in enumerate(layers):
            A[low], A[high] = (
                c * A[low] - 1j * s * A[high],
                c * A[high] - 1j * s * A[low],
            )
            A[:, low], A[:, high] = (
                c * A[:, low] + 1j * s * A[:, high],
                c * A[:, high] + 1j * s * A[:, low],
            )
            A[np.ix_(low, low)] += p * A[np.ix_(high, high)]
            A[high] *= root
            A[:, high] *= root
            if k + 1 == n // 2:
                A *= factors
        return A * odd * phase

    R = np.eye(D, dtype=complex) / D
    for it in range(10000):
        B = step(R)
        change = np.max(np.abs(B - R)) * D
        R = (B + B.conj().T) / (2 * np.trace(B).real)
        if change < 1e-12:
            break
    else:
        raise RuntimeError("stopping criterion not met")
    resid = np.max(np.abs(step(R) - R)) * D
    if np.min(np.linalg.eigvalsh(R)) < -1e-11 or not resid < 2e-12:
        raise ArithmeticError("density or residual")
    return height, R, it + 1, resid


def compare(height, R, bias):
    W = np.exp(-bias * height)
    W /= W.sum()
    TV = np.sum(abs(R.diagonal() - W)) / 2
    trace = np.sum(abs(np.linalg.eigvalsh(R - np.diag(W)))) / 2
    return float(TV), float(trace)


if __name__ == "__main__":
    for d, K in [
        (0, 25 / 9),
        (0.5, 2.705721320715),
        (0.7, 2.6132473199),
        (0.9, 3.5701069771),
    ]:
        for n in (2, 4, 6, 8):
            h, R, it, resid = steady(n, n // 2, 0.8, 0.6, d, 0.6 + 0.8j, 1.0)
            tv, tr = compare(h, R, np.log1p(K * np.expm1(1 / n)))
            linear = compare(h, R, K / n)[0]
            ref = compare(h, R, np.log1p(np.expm1(1 / n) / 0.36))[1]
            if d == 0 and not ref < 1e-10:
                raise ArithmeticError("canonical check")
            print(
                f"{d:.1f} {n:2d} steps {it:4d} residual {resid:.2e} TV {tv:.7f} trace {tr:.7f} linear-tilt-TV {linear:.7f} classical-ref-trace {ref:.7f}"
            )
