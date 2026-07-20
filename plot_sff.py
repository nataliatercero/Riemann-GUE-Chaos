import pandas as pd
import matplotlib.pyplot as plt

DATA_FILE = "sff_data.csv"
OUTPUT_FILE = "sff_plot.png"
THEORETICAL_PLATEAU = 200

CURVE_COLOR = "#2a78d6"
REFERENCE_COLOR = "#52514e"
GRID_COLOR = "#e1e0d9"


def main():
    df = pd.read_csv(DATA_FILE)

    plt.rcParams["mathtext.fontset"] = "cm"
    plt.rcParams["font.family"] = "serif"

    fig, ax = plt.subplots(figsize=(8, 6))

    ax.plot(df["t"], df["K"], color=CURVE_COLOR, linewidth=1.8,
             label="Numerical SFF ($N = 50$ realizations)")
    ax.axhline(THEORETICAL_PLATEAU, color=REFERENCE_COLOR, linestyle="--", linewidth=1.2,
               label=f"Theoretical plateau ($L = {THEORETICAL_PLATEAU}$)")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("$t$", fontsize=13)
    ax.set_ylabel("$K(t)$", fontsize=13)
    ax.set_title("Spectral Form Factor of the GUE Ensemble", fontsize=13)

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
