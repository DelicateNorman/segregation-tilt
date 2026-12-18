"""Enclose a necessary segregation tilt using the alternating bulk recurrence."""

from flint import arb, acb, ctx

ctx.prec = 256


def require(ok):
    if not ok:
        raise ArithmeticError("insufficient enclosure or invalid input")


def enclose(c, s, d, u, gsteps):
    require(gsteps % 2 == 0 and gsteps > 0 and 0 <= d < 1 and c > 0 and s > 0)
    r = d * d
    phase = [acb(1)]
    for k in range(2 * gsteps + 4):
        phase.append(phase[-1] * u.conjugate())
    z = {}
    j = arb(0)
    for t in range(gsteps):
        p = t % 2
        if t >= gsteps - 2:
            j += z.get((p, 1), acb(0)).imag
        out = {}
        for i in range(2):
            e = 1 if i == p else -1
            for k in range(1, 2 * t + 2):
                h = e if k % 2 == 0 else -e

                def get(a, distance):
                    return z.get((a, distance), acb(0))

                if i == p and k == 1:
                    v = get(i, k).conjugate() + acb(0, 1)
                else:
                    v = (
                        c * c * get(i, k)
                        + s * s * get(1 - i, k + h - e)
                        + acb(0, 1) * s * c * (get(i, k + h) - get(1 - i, k - e))
                    )
                out[i, k] = v * r * (phase[k] if p else 1)
        z = out
    z0 = (c / s) ** 2
    err = z0 * r ** (gsteps - 1) * (1 + r) / (1 - r)
    return 1 + z0 * (1 - j) + arb(0, err.upper())


if __name__ == "__main__":
    # exp(i g)=3/5 + 4i/5, cos(theta)=4/5. Real bounds use decimals.
    c, s = arb(4) / 5, arb(3) / 5
    u = acb(s, c)
    for d0, lo, hi in [
        ("0.0", "2.77777777", "2.77777778"),
        ("0.5", "2.70572132", "2.70572133"),
        ("0.7", "2.61324731", "2.61324732"),
        ("0.9", "3.57010697", "3.57010698"),
    ]:
        K = enclose(c, s, arb(d0), u, 128)
        print(d0, K)
        require(arb(lo) < K < arb(hi))
        try:
            require(arb(lo) < enclose(c, s, arb(d0), u, 2) < arb(hi))
        except ArithmeticError:
            require(d0 != "0.0")
            print("two layers insufficient:", d0)
        else:
            require(d0 == "0.0")
