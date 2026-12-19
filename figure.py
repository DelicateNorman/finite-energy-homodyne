"""A regular four-angle example; no data are sampled by the verifier."""

import numpy as np
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from scipy.special import eval_hermite

navy = "#172f4c"
teal = "#04776c"
rust = "#bb4b20"
plt.rcParams.update(
    {
        "font.size": 10,
        "text.color": navy,
        "axes.labelcolor": navy,
        "ytick.color": navy,
        "xtick.color": navy,
        "axes.titleweight": "bold",
        "axes.titlesize": 11,
    }
)
fig, (a, b, c) = plt.subplots(
    1, 3, figsize=(10.9, 3.18), gridspec_kw={"width_ratios": [0.92, 1, 1]}
)
x = np.linspace(-5.8, 5.8, 400)
z = x[None, :] + 1j * x[:, None]
u = np.imag(z**4) * np.exp(-(abs(z) ** 2) / 4)
a.imshow(
    u,
    extent=(-5.8, 5.8, -5.8, 5.8),
    origin="lower",
    cmap=LinearSegmentedColormap.from_list("sign", [rust, "#fff", teal]),
)
for j in range(4):
    d = np.exp(1j * j * np.pi / 4)
    a.plot([-9 * d.real, 9 * d.real], [-9 * d.imag, 9 * d.imag], color=navy, lw=0.9)
a.set(
    xlim=(-5.8, 5.8),
    ylim=(-5.8, 5.8),
    xticks=[],
    yticks=[],
    xlabel="Four measured lines",
    title="Weyl difference  ·  m = 4",
)
t = np.linspace(-4.2, 4.2, 500)
vac = np.pi ** (-0.25) * np.exp(-t * t / 2)
h4 = vac * eval_hermite(4, t) / np.sqrt(16 * 24)
for ax, angle, name in [
    (b, np.pi / 4, r"Measured  ·  $\theta=\pi/4$"),
    (c, np.pi / 8, r"Between lines  ·  $\theta=\pi/8$"),
]:
    for s, col, ls, lab in [(1, teal, "-", "f"), (-1, rust, "--", "g")]:
        rho = abs(vac + s * 1j * np.exp(-4j * angle) * h4) ** 2 / 2
        ax.plot(t, rho, color=col, ls=ls, lw=2.2, label=lab)
    ax.set(xlim=(-4, 4), ylim=(0, 0.8), xlabel="Quadrature outcome", title=name)
    ax.grid(axis="y", lw=0.7, alpha=0.25)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, loc="upper right")
b.set_ylabel("Probability density")
fig.tight_layout(w_pad=1.5)
fig.savefig("homodyne.png", dpi=190, bbox_inches="tight", pad_inches=0.07)
