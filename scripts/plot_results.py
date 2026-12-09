"""Render publication-style figures from the Julia experiment CSVs."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
ASSETS = ROOT / "assets"
ASSETS.mkdir(exist_ok=True)
POTENTIALS = [("cosine", "Cosine potential"), ("doublewell", "Quartic double well")]
METHODS = [("em", "Euler–Maruyama"), ("rwm", "Random-walk Metropolis"), ("mala", "MALA")]
BLUE, ORANGE, GREEN, GRAY = "#167eab", "#d27a2d", "#16876e", "#64748b"

plt.rcParams.update({
    "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.alpha": 0.18, "axes.labelcolor": "#27364a",
    "text.color": "#27364a", "axes.titleweight": "bold", "figure.facecolor": "white",
})


def read(potential, kind):
    return np.genfromtxt(RESULTS / f"{potential}_{kind}.csv", delimiter=",",
                         names=True, dtype=None, encoding="utf-8")


def export(fig, name):
    fig.savefig(ASSETS / name, dpi=160, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def equilibrium():
    for initial in ("uniform", "gibbs"):
        fig, axes = plt.subplots(2, 3, figsize=(11.6, 5.8), sharex=True)
        for i, (potential, title) in enumerate(POTENTIALS):
            ref = read(potential, "reference")
            dat = read(potential, "equilibrium")
            for j, (method, name) in enumerate(METHODS):
                ax = axes[i, j]
                subset = dat[(dat["method"] == method) & (dat["initial"] == initial)]
                for t, c, alpha in [(0, GRAY, .7), (5, ORANGE, .9), (10, BLUE, 1)]:
                    a = subset[np.isclose(subset["t"], t)]
                    ax.step(a["x"], a["density"], where="mid", color=c, lw=1.3,
                            alpha=alpha, label=f"t = {t}")
                ax.plot(ref["x"], ref["gibbs"], color="#152238", lw=1.8,
                        linestyle="--", label="Gibbs density")
                ax.set_title(f"{name}" if i == 0 else "")
                ax.set_xlim(-np.pi, np.pi)
                ax.set_ylim(bottom=0)
                if j == 0:
                    ax.set_ylabel(f"{title}\nProbability density")
                if i == 1:
                    ax.set_xlabel("Position")
        handles, labels = axes[0, 0].get_legend_handles_labels()
        # The time variable is physical only for EM; for MH/MALA it indexes dt-scaled iterations.
        labels[:3] = ["Initial", "5 / dt steps", "10 / dt steps"]
        fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.94),
                   ncol=4, frameon=False)
        fig.suptitle("Convergence from a uniform ensemble" if initial == "uniform"
                     else "Stationarity from Gibbs-distributed initial conditions",
                     x=0.5, y=0.995, fontsize=15, fontweight="bold")
        fig.tight_layout(rect=(0, 0, 1, .87), h_pad=2.2)
        export(fig, "equilibrium.png" if initial == "uniform" else "stationarity.png")


def transport():
    fig, axes = plt.subplots(2, 3, figsize=(11.6, 5.9), sharex=True)
    for i, (potential, title) in enumerate(POTENTIALS):
        a = read(potential, "transport")
        for j, (key, se, reference, label, color) in enumerate([
            ("D", "se_D", float(a["D_theory"][0]), "Einstein diffusion", BLUE),
            ("rho", "se_rho", float(a["rho_theory"][0]), "Green–Kubo transport", ORANGE),
            ("D_plus_rho", "se_sum", float(a["D_theory"][0]+a["rho_theory"][0]),
             "Complementary identity", GREEN),
        ]):
            ax = axes[i, j]
            ax.plot(a["t"], a[key], color=color, lw=1.8, label="Monte Carlo")
            ax.fill_between(a["t"], a[key]-1.96*a[se], a[key]+1.96*a[se], color=color, alpha=.19,
                            label="Approx. 95% MC interval")
            ax.axhline(reference, color="#152238", linestyle="--", lw=1.3, label="Theory")
            if i == 0:
                ax.set_title(label)
            if j == 0:
                ax.set_ylabel(f"{title}\nCoefficient")
            if i == 1:
                ax.set_xlabel("Physical time")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(.5,.94), ncol=3, frameon=False)
    fig.suptitle("Monte Carlo estimates of transport coefficients", fontsize=15, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, .87), h_pad=2.1)
    export(fig, "transport.png")

    fig, axes = plt.subplots(1, 2, figsize=(9.4, 3.25), sharex=True)
    for ax, (potential, title) in zip(axes, POTENTIALS):
        a = read(potential, "transport")
        ax.plot(a["t"], a["se_D"], label="Einstein", color=BLUE, lw=1.8)
        ax.plot(a["t"], a["se_rho"], label="Green–Kubo", color=ORANGE, lw=1.8)
        ax.set_title(title)
        ax.set_xlabel("Physical time")
        ax.set_ylabel("Monte Carlo standard error")
        ax.set_ylim(bottom=0)
        ax.legend(frameon=False)
    fig.suptitle("Statistical precision of the two estimators", fontsize=14, fontweight="bold")
    fig.tight_layout()
    export(fig, "uncertainty.png")


if __name__ == "__main__":
    equilibrium()
    transport()
    print(f"Figures saved to {ASSETS}")
