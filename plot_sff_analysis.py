import pandas as pd
import matplotlib.pyplot as plt

GUE_FILE = "sff_data.csv"
ZETA_FILE = "zeta_data.csv"
OUTPUT_FILE = "gue_zeta_smoothed.png"
THEORETICAL_PLATEAU = 200
SMOOTHING_WINDOW = 7

GUE_COLOR = "#2a78d6"
ZETA_COLOR = "#c1440e"
REFERENCE_COLOR = "#52514e"
GRID_COLOR = "#e1e0d9"


def smooth(series, window=SMOOTHING_WINDOW):
    return series.rolling(window=window, center=True, min_periods=1).mean()


def main():
    gue = pd.read_csv(GUE_FILE)
    zeta = pd.read_csv(ZETA_FILE)

    gue_smooth = smooth(gue["K"])
    zeta_smooth = smooth(zeta["K"])

    plt.rcParams["mathtext.fontset"] = "cm"
    plt.rcParams["font.family"] = "serif"

    fig, ax = plt.subplots(figsize=(8, 6))

    ax.plot(gue["t"], gue["K"], color=GUE_COLOR, linewidth=0.6, alpha=0.2)
    ax.plot(zeta["t"], zeta["K"], color=ZETA_COLOR, linewidth=0.6, alpha=0.2)

    ax.plot(gue["t"], gue_smooth, color=GUE_COLOR, linewidth=1.8,
             label="GUE (Random Matrix Theory)")
    ax.plot(zeta["t"], zeta_smooth, color=ZETA_COLOR, linewidth=1.4,
             label="Riemann Zeros")
    ax.axhline(THEORETICAL_PLATEAU, color=REFERENCE_COLOR, linestyle="--", linewidth=1.2,
               label=f"Theoretical plateau ($L = {THEORETICAL_PLATEAU}$)")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("$t$", fontsize=13)
    ax.set_ylabel("$K(t)$", fontsize=13)
    ax.set_title("Spectral Form Factor: GUE vs. Riemann Zeros (Smoothed)", fontsize=13)

    ax.grid(True, which="major", color=GRID_COLOR, linewidth=0.6, alpha=0.9)
    ax.grid(True, which="minor", color=GRID_COLOR, linewidth=0.4, alpha=0.4)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.legend(frameon=False, fontsize=10)

    fig.tight_layout()
    fig.savefig(OUTPUT_FILE, dpi=300)
    plt.show()


if __name__ == "__main__":
    main()
