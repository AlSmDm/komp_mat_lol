import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

def plot_light_time_error(tau12, tau23, ref_tau12, ref_tau23):
    err_tau12 = tau12 - ref_tau12
    err_tau23 = tau23 - ref_tau23

    idx = np.arange(N)
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 10))
    ax1.plot(idx, tau23, label='t3 - t2 (вычисленное)')
    ax1.plot(idx, ref_tau23, '--', label='t3 - t2 (референс)')
    ax1.plot(idx, tau12, label='t2 - t1 (вычисленное)')
    ax1.plot(idx, ref_tau12, '--', label='t2 - t1 (референс)')
    ax1.set_ylabel('Интервал, с')
    ax1.set_title('Сравнение интервалов light time')
    ax1.legend()
    ax1.grid(True)

    ax2.plot(idx, err_tau23, label='t3 - t2')
    ax2.plot(idx, err_tau12, label='t2 - t1')
    ax2.set_ylabel('Погрешность, с')
    ax2.set_title('Погрешности интервалов light time')
    ax2.legend()
    ax2.grid(True)

    plt.tight_layout()
    plt.savefig('results/light_time_error.png', dpi=300)


if __name__ == '__main__':
    df = pd.read_csv("results/light_time_summary.csv")
    ref_data = np.loadtxt("../files/lt_4.txt")

    N = min(len(ref_data), len(df))
    df = df.iloc[:N]
    ref_data = ref_data[:N]

    ref_tau23 = ref_data[:, 1]
    ref_tau12 = ref_data[:, 2]

    tau12 = df["tau12"].to_numpy()
    tau23 = df["tau23"].to_numpy()

    err_tau12 = tau12 - ref_tau12
    err_tau23 = tau23 - ref_tau23

    print(f"t3 - t2: средняя погрешность    = {np.mean(err_tau23):.12f} с")
    print(f"t3 - t2: наибольшая погрешность = {np.max(np.abs(err_tau23)):.12f} с")
    print(f"t3 - t2: RMS погрешность        = {np.sqrt(np.mean(err_tau23 ** 2)):.12f} с")

    print(f"t2 - t1: средняя погрешность    = {np.mean(err_tau12):.12f} с")
    print(f"t2 - t1: наибольшая погрешность = {np.max(np.abs(err_tau12)):.12f} с")
    print(f"t2 - t1: RMS погрешность        = {np.sqrt(np.mean(err_tau12 ** 2)):.12f} с")

    plot_light_time_error(tau12, tau23, ref_tau12, ref_tau23)