"""Check the finite-size linear response in two different state spaces."""

from itertools import combinations
import numpy as np


def frames(n):
    for parity in (0, 1):
        yield [(i, i + 1) for i in range(parity, n - 1, 2)]


def reduced(n, c, s, d, u):
    R = np.zeros((n, n), dtype=complex)
    f = np.zeros(n - 1)
    # Finite geometry: endpoints 0,n-1 are idle in the odd half-step for n even.
    ops = []
    for pairs in frames(n):
        v = np.eye(n, dtype=complex)
        a = np.ones(n)
        for i, j in pairs:
            v[i, i] = v[j, j] = c
            v[i, j] = v[j, i] = -1j * s
            a[i] = a[j] = d
        ops.append((pairs, v, a))
    h = u ** np.arange(n)
    for loop in range(2000):
        prev = R.copy()
        for pairs, v, a in ops:
            old = R
            R = v @ R @ v.conj().T
            np.fill_diagonal(R, 0)
            for i, j in pairs:
                f[i] = 1 / s**2 - 2 * c / s * old[i, j].imag
                R[i, j] = old[i, j].conjugate() + 1j * c / s
                R[j, i] = R[i, j].conjugate()
            R *= np.outer(a, a)
        R *= np.outer(h, h.conj())
        if np.max(abs(R - prev)) < 1e-14:
            break
    else:
        raise ArithmeticError("convergence")
    b = -np.r_[0, np.cumsum(f)]
    np.fill_diagonal(R, b - b.mean())
    return R


def masks(n, m):
    return np.array(
        [[int(j in config) for j in range(n)] for config in combinations(range(n), m)]
    )


def lift(H, X):
    # Occupation matrix of the second quantization, with parity between endpoints.
    d = len(X)
    out = np.zeros((d, d), complex)
    for a, x in enumerate(X):
        out[a, a] = x @ H.diagonal()
        for b, y in enumerate(X):
            diff = np.flatnonzero(x - y)
            if len(diff) == 2:
                i, j = diff
                phase = (-1) ** int(x[i + 1 : j].sum())
                out[a, b] = phase * (H[i, j] if x[i] else H[j, i])
    return out


def full(n, m, c, s, d, u):
    # Schrödinger channel on the full number sector, no fermion formula.
    X = masks(n, m)
    D = len(X)
    ident = np.eye(D, dtype=complex)
    E = np.eye(D * D, dtype=complex)
    f = np.zeros(D**2, complex)
    states = {tuple(x): i for i, x in enumerate(X)}
    for pairs in frames(n):
        U = ident.copy()
        noise = np.ones((D, D))
        source = np.zeros(D)
        for i, j in pairs:
            V = ident.copy()
            for a, x in enumerate(X):
                if x[i] == x[j]:
                    continue
                y = x.copy()
                y[i], y[j] = x[j], x[i]
                V[a, a] = c
                V[states[tuple(y)], a] = -1j * s
            U = V @ U
            for index in (i, j):
                noise *= np.where(X[:, index, None] != X[None, :, index], d, 1.0)
            source += X[:, i] - X[:, j]
        op = np.kron(U, U.conj()) * noise.reshape(-1, 1)
        E = op @ E
        f = op @ f + np.diag(source).ravel()
    phase = u ** (X @ np.arange(n))
    a = np.outer(phase, phase.conj()).ravel()
    E *= a[:, None]
    f *= a
    return np.linalg.solve(
        np.eye(D * D) - E + np.outer(ident.ravel(), ident.ravel()) / D, f
    ).reshape(D, D)


if __name__ == "__main__":
    for params in [
        (4 / 5, 3 / 5, 0.7, (3 + 4j) / 5),
        (3 / 5, 4 / 5, 0.5, -1j),
        (4 / 5, 3 / 5, 0.0, 1.0),
    ]:
        for n, m in [(2, 1), (4, 1), (4, 2), (5, 2), (6, 3), (6, 4)]:
            B = reduced(n, *params)
            R = full(n, m, *params)
            error = np.max(abs(lift(B, masks(n, m)) - R))
            print(params[2], n, m, "max difference", error)
            if not error < 1e-10:
                raise ArithmeticError("full response mismatch")

            if n == 6 and m == 3 and params[2] == 0.7:
                wrong = lift(B.T, masks(n, m))
                print("wrong complex orientation error", np.max(abs(wrong - R)))
                if np.max(abs(wrong - R)) < 1e-3:
                    raise ArithmeticError("missed sign control")
