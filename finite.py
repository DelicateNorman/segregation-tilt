"""Independent small-column interval check via propagation of matrix units."""

from itertools import combinations, product
from flint import acb, acb_mat, arb, ctx
from bulk import require, enclose


def finite(n, m, c, s, d, u, lam, K):
    require(1 <= m < n and 0 <= d < 1 and lam >= 0)
    X = list(combinations(range(n), m))
    D = len(X)
    which = {x: i for i, x in enumerate(X)}
    imag_unit = acb(0, 1)
    p = 1 - (-lam / n).exp()
    a = (1 - p).sqrt()

    def swap(x, i):
        return tuple(j + int(j == i) - int(j == i + 1) for j in x)

    def unitary(x, i):
        if (i in x) == (i + 1 in x):
            return [(x, acb(1))]
        return [(x, acb(c)), (swap(x, i), -imag_unit * s)]

    def unstable(x, i):
        return i not in x and i + 1 in x

    def bond(i, x, y):
        for (v, left), (w, r) in product(unitary(x, i), unitary(y, i)):
            z = left * r.conjugate()
            for k in (i, i + 1):
                if (k in v) != (k in w):
                    z *= d
            if unstable(v, i) and unstable(w, i):
                yield swap(v, i), swap(w, i), p * z
            if unstable(v, i):
                z *= a
            if unstable(w, i):
                z *= a
            yield v, w, z

    def index(x, y):
        return which[x] * D + which[y]

    A = acb_mat(D**2, D**2)
    rhs = acb_mat(D**2, 1)
    for x, y in product(X, repeat=2):
        col = index(x, y)
        A[col, col] = 1
        if x == y:
            rhs[col, 0] = arb(1) / D
            for v in X:
                A[index(v, v), col] += arb(1) / D
        states = {(x, y): acb(1)}
        for parity in (0, 1):
            for i in range(parity, n - 1, 2):
                B = {}
                for (v, w), z in states.items():
                    for left, r, coeff in bond(i, v, w):
                        B[left, r] = B.get((left, r), acb(0)) + z * coeff
                states = B
        for (v, w), z in states.items():
            A[index(v, w), col] -= z * u ** sum(v) * (u.conjugate() ** sum(w))
    R = A.solve(rhs)
    ratio = 1 + K * ((lam / n).exp() - 1)
    ww = [ratio ** (-sum(x)) for x in X]
    norm = sum(ww)
    return sum(abs(R[index(x, x), 0].real - w / norm) for x, w in zip(X, ww)) / 2


if __name__ == "__main__":
    ctx.prec = 192
    c, s = arb(4) / 5, arb(3) / 5
    u = acb(s, c)
    for tag in ("0.0", "0.5", "0.7", "0.9"):
        d = arb(tag)
        k = enclose(c, s, d, u, 128)
        for n in (2, 4):
            tv = finite(n, n // 2, c, s, d, u, arb(1), k)
            print("d", tag, "N", n, "TV", tv)
            if tag == "0.0":
                require(tv < arb("1e-25"))
            else:
                require(tv > 0 and tv.rad() < arb("1e-8"))

            if tag == "0.9":
                if n == 2:
                    require(tv > arb("0.02626") and tv < arb("0.02627"))
                if n == 4:
                    require(tv > arb("0.04229") and tv < arb("0.04230"))
