import pandas as pd
import matplotlib.pyplot as plt

DATA_FILE = "data.csv"


def main():
    df = pd.read_csv(DATA_FILE)

    fig, ax = plt.subplots(figsize=(8, 6))
    ax.plot(df["t"], df["K"], linewidth=1.2)

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("t")
    ax.set_ylabel("K(t)")
    ax.set_title("Spectral Form Factor (Dip-Ramp-Plateau)")
    ax.grid(True, which="both", linestyle="--", alpha=0.4)

    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
