"""Plot both weighted singular value curves for two examples."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import expm, eigvalsh
from verify import CASES, make


def mat(M):
    return np.array(M.tolist(), dtype=complex)


fig, axes = plt.subplots(1, 2, figsize=(9, 3.65))
for ax, case in zip(axes, [CASES[0], CASES[2]]):
    eta, v, a, b = map(float, case)
    _, gain, forms = make(case)
    d = float(gain)
    t = np.linspace(0, 1.97 * a, 600)
    ax.axhline(d, color="#657181", linestyle=":", lw=1.6)
    for A, X, Y, t0, p, sgn in forms:
        A, X, Y = map(mat, (A, X, Y))

        def L(x):
            K = expm(x * A)
            return 0.5 * np.log(eigvalsh(K.conj().T @ Y @ K, X)[-1]) - float(p) * x

        if abs(L(float(t0)) - d) > 1e-12:
            raise ArithmeticError("equality")
        c = "#006b60" if sgn > 0 else "#ba4c29"
        ax.plot(
            t,
            [L(i) for i in t],
            color=c,
            lw=2.1,
            ls="-" if sgn > 0 else "--",
            label=r"$L_+(t)-pt$" if sgn > 0 else r"$L_-(t)-qt$",
        )
        ax.scatter([float(t0)], [d], s=60, facecolor=c, edgecolor="white", zorder=5)
        ax.text(
            float(t0),
            d * 1.07,
            f"{float(t0):.1f}",
            color=c,
            ha="left" if sgn > 0 else "right",
            fontsize=11,
        )
    ax.set(xlim=(0, t[-1]), ylim=(-0.25 * d, 1.3 * d), xlabel="Dwell time")
    ax.set_title(rf"$\eta={eta},\quad v={v}$", fontsize=13, color="#162F4C")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#e6ebf0")
    axes[0].set_ylabel("Adjusted log norm")
fig.legend(
    *axes[1].get_legend_handles_labels(),
    ncol=2,
    loc="lower center",
    frameon=False,
    fontsize=12,
)
fig.tight_layout(rect=(0, 0.1, 1, 1))
fig.savefig("envelopes.png", dpi=210)
