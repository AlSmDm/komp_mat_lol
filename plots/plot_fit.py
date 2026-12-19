import glob
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd


def plot_residuals():
    files = sorted(glob.glob("results/fit_iter_*_residuals.csv"))

    if not files:
        raise FileNotFoundError("Не найдены файлы с невязками в results/")

    residuals = []
    times = []

    for file in files:
        df = pd.read_csv(file)
        times.append(df.iloc[:, 0].to_numpy())
        residuals.append(df.iloc[:, 1].to_numpy())

    fig, axes = plt.subplots(len(files), 1,
        figsize=(12, 3 * len(files)), sharex=True)

    if len(files) == 1:
        axes = [axes]

    for i, ax in enumerate(axes):
        r = residuals[i]
        rms = np.sqrt(np.mean(r ** 2))

        ax.plot(times[i], r, ".", markersize=2)
        ax.axhline(0, color="black", linewidth=0.5)
        ax.set_ylabel("Residual, Hz")
        ax.set_title(f"Iteration {i}, RMS = {rms:.12f} Hz")
        ax.grid(True)

    axes[-1].set_xlabel("Time, ET, s")
    plt.tight_layout()
    plt.savefig("results/residuals_by_iter.png", dpi=300)
    plt.close()

    plt.figure(figsize=(12, 6))

    for i in range(len(files)):
        plt.plot(times[i], residuals[i], ".", markersize=2,
                 label=f"Iteration {i}")

    plt.axhline(0, color="black", linewidth=0.5)
    plt.xlabel("Time, ET, s")
    plt.ylabel("Residual, Hz")
    plt.title("Doppler residuals")
    plt.legend()
    plt.grid(True)
    plt.tight_layout()
    plt.savefig("results/residuals_overlay.png", dpi=300)
    plt.close()

    last = residuals[-1]

    plt.figure(figsize=(10, 5))
    plt.hist(last, bins=80, edgecolor="black")
    plt.xlabel("Residual, Hz")
    plt.ylabel("Count")
    plt.title("Residuals histogram")
    plt.grid(True)
    plt.tight_layout()
    plt.savefig("results/residuals_hist.png", dpi=300)
    plt.close()

    print("\nDoppler residuals:")

    for i, r in enumerate(residuals):
        print(f"\nIteration {i}:")
        print(f"Mean error = {np.mean(r):.12f} Hz")
        print(f"Maximum error = {np.max(np.abs(r)):.12f} Hz")
        print(f"RMS = {np.sqrt(np.mean(r ** 2)):.12f} Hz")


def plot_summary():
    data = np.loadtxt("results/fit_summary.txt", skiprows=1)

    iterations = data[:, 0]
    rms = data[:, 1]
    delta = data[:, 3:9]

    # RMS по итерациям
    plt.figure(figsize=(8, 5))
    plt.semilogy(iterations, rms, "o-")
    plt.xlabel("Iteration")
    plt.ylabel("RMS, Hz")
    plt.title("RMS vs iteration")
    plt.grid(True)
    plt.tight_layout()
    plt.savefig("results/rms_vs_iter.png", dpi=300)
    plt.close()

    pos_norm = np.linalg.norm(delta[:, :3], axis=1)
    vel_norm = np.linalg.norm(delta[:, 3:], axis=1)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

    ax1.semilogy(iterations, pos_norm, "o-")
    ax1.set_xlabel("Iteration")
    ax1.set_ylabel("|dr|, km")
    ax1.set_title("Position corrections")
    ax1.grid(True)

    ax2.semilogy(iterations, vel_norm, "o-")
    ax2.set_xlabel("Iteration")
    ax2.set_ylabel("|dv|, km/s")
    ax2.set_title("Velocity corrections")
    ax2.grid(True)

    plt.tight_layout()
    plt.savefig("results/delta_norm.png", dpi=300)
    plt.close()

    print("\nFit summary:")
    for i in range(len(iterations)):
        print(
            f"Iteration {int(iterations[i])}: "
            f"RMS = {rms[i]:.12f} Hz, "
            f"|dr| = {pos_norm[i]:.12g} km, "
            f"|dv| = {vel_norm[i]:.12g} km/s"
        )


if __name__ == "__main__":
    plot_residuals()
    plot_summary()
    print("\nPlotting finished.")