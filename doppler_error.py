import numpy as np
import matplotlib.pyplot as plt

def read_times_file(path):
    data = []
    with open(path, 'r') as f:
        for line in f:
            parts = line.split()
            if len(parts) == 3:
                data.append(list(map(float, parts)))
    return np.array(data)

def main():
    file = "doppler comparison.txt"
    data = read_times_file(file)

    F2, obs, err = data[:, 0], data[:, 1], data[:, 2]

    w = 50
    smooth_F2 = np.convolve(F2, np.ones(w) / w, mode="valid")
    smooth_obs = np.convolve(obs, np.ones(w) / w, mode="valid")
    smooth_err = np.convolve(err, np.ones(w) / w, mode="valid")

    print(f"Cредняя погрешность = {np.mean(err):.9f} Гц")
    print(f"Наибольшая погрешность = {np.max(np.abs(err)):.9f} Гц")

    idx = np.arange(len(F2))
    smooth_idx = idx[w - 1:]
    fig, axes = plt.subplots(2, 1, figsize=(12, 10))

    ax = axes[0]
    ax.plot(smooth_idx, smooth_F2, label='F2')
    ax.plot(smooth_idx, smooth_obs, '--', label='obs')
    ax.set_ylabel('Частота, Гц')
    ax.set_title('Сравнение ramped two way doppler')
    ax.legend()
    ax.grid(True)

    ax = axes[1]
    ax.plot(smooth_idx, smooth_err)
    ax.set_ylabel('Погрешность, Гц')
    ax.set_title('Погрешности ramped two way doppler')
    ax.grid(True)

    plt.tight_layout()
    plt.savefig('doppler_error.png', dpi=300)


if __name__ == '__main__':
    main()