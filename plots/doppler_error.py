import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

def plot_doppler_error(F2, obs, err):
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(14, 10))

    ax1.plot(np.arange(len(F2)), F2, label='F2')
    ax1.plot(np.arange(len(obs)), obs, label='obs')
    ax1.set_ylabel('Частота, Гц')
    ax1.set_title('Сравнение ramped two-way doppler')
    ax1.legend()
    ax1.grid(True)

    ax2.plot(np.arange(len(err)), err)
    ax2.axhline(0, color='k', lw=0.5)
    ax2.set_xlabel('Индекс наблюдения')
    ax2.set_ylabel('Погрешность F − obs, Гц')
    ax2.set_title('Невязки доплера')
    ax2.grid(True)

    plt.tight_layout()
    plt.savefig('results/doppler_error.png', dpi=300)

if __name__ == '__main__':
    data = pd.read_csv("results/doppler_summary.csv")
    F2, obs, err = data["F2"].to_numpy(), data["obs"].to_numpy(), data["error"].to_numpy()
    plot_doppler_error(F2, obs, err)

    print(f"Средняя ошибка доплеровского сдвига    = {err.mean():.12f} Гц")
    print(f"RMS ошибки доплеровского сдвига        = {np.sqrt(np.mean(err**2)):.12f} Гц")
    print(f"Наибольшая ошибка доплеровского сдвига = {np.max(np.abs(err)):.12f} Гц")