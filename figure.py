"""Floating visualization. For interval results use bulk.py."""

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from response import reduced


def halfsteps(c, s, r, g, M):
    # Flatten bulk transfer into arrays indexed by parity and separation.
    Z = np.zeros((len(r), 2, 2 * M + 5), complex)
    phase = np.exp(-1j * g * np.arange(2 * M + 5))
    total = np.zeros_like(r)
    for t in range(M):
        a = t % 2
        if t >= M - 2:
            b = Z[:, a, 1].imag.copy()
            total += b
        W = np.zeros_like(Z)
        for i in [0, 1]:
            e = 1 if i == a else -1
            k = np.arange(1 + int(i == a), 2 * t + 2)
            h = np.where((i + k) % 2 == a, 1, -1)
            W[:, i, k] = (
                c * c * Z[:, i, k]
                + s * s * Z[:, 1 - i, k + h - e]
                + 1j * s * c * (Z[:, i, k + h] - Z[:, 1 - i, k - e])
            )
        W[:, a, 1] = Z[:, a, 1].conj() + 1j
        Z = W * r[:, None, None]
        if a:
            Z *= phase
    return 1 + (c / s) ** 2 * (1 - total)


if __name__ == "__main__":
    navy = "#162f4c"
    teal = "#007267"
    rust = "#ac4820"
    slate = "#536987"
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.2))
    fig.subplots_adjust(left=0.078, right=0.98, top=0.73, bottom=0.16, wspace=0.31)
    fig.text(
        0.05,
        0.908,
        "Can a single tilt predict the whole column?",
        fontsize=16,
        color=navy,
        weight="bold",
    )
    fig.text(
        0.05,
        0.824,
        "Linear response at zero drive. Exchange sine 3/5. The field case has phase factor (3+4i)/5 per height.",
        fontsize=10.7,
        color=navy,
    )
    ax = axs[0]
    x = np.linspace(0, 0.906, 125)
    for g, color in [(0, slate), (np.arctan(4 / 3), teal)]:
        ax.plot(x, halfsteps(0.8, 0.6, x * x, g, 148), lw=2.5, color=color)
    ax.text(0.26, 3, "With field", color=teal)
    ax.text(0.48, 1.58, "No field", color=slate)
    ax.scatter(
        [0.5, 0.7, 0.9],
        [2.7057213207, 2.6132473199, 3.5701069771],
        s=35,
        color=rust,
        zorder=4,
    )
    ax.set(
        xlim=(0, 0.93),
        ylim=(1, 4),
        ylabel="Bulk tilt coefficient K",
        xlabel="Single-site coherence retention d",
    )
    ax = axs[1]
    n = 32
    for d, color in [(0.9, rust), (0.7, teal)]:
        R = reduced(n, 0.8, 0.6, d, 0.6 + 0.8j)
        y = (R.diagonal()[:-2] - R.diagonal()[2:]).real / 2
        ax.plot(np.arange(1, n - 1), y, ".-", lw=1.6, ms=6, color=color)
        ax.text(12, y[14] + (0.17 if d == 0.9 else 0.13), f"d = {d}", color=color)
    ax.set(
        xlim=(0, 31),
        ylim=(2.34, 4.12),
        xlabel="Central layer of a three-site window",
        ylabel="Two-bond mean tilt, 32 sites",
    )
    for ax in axs:
        ax.grid(color="#d7dfe7", lw=0.6)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_axisbelow(True)
        ax.tick_params(colors=navy)
    fig.savefig("tilt.png", dpi=150)
