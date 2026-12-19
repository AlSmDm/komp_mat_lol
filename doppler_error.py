import os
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


def stats(name, err):
    m = np.abs(err) < 1e3           # грубый фильтр выбросов
    n_out = int(np.sum(~m))
    e = err[m]
    print(f"\n=== {name} ===")
    if n_out:
        print(f"  отброшено выбросов (|err|>=1000 Гц): {n_out}")
    print(f"  mean  = {e.mean(): .9f} Гц")
    print(f"  RMS   = {np.sqrt(np.mean(e**2)):.9f} Гц")
    print(f"  max   = {np.max(np.abs(e)):.9f} Гц")


def main():
    file_srp    = "doppler comparison.txt"
    file_no_srp = "doppler comparison no_srp.txt"

    data = read_times_file(file_srp)
    F2, obs, err = data[:, 0], data[:, 1], data[:, 2]
    idx = np.arange(len(F2))
    valid = np.abs(err) < 1e3

    have_nsrp = os.path.exists(file_no_srp)
    if have_nsrp:
        data_ns = read_times_file(file_no_srp)
        F2_ns, err_ns = data_ns[:, 0], data_ns[:, 2]
        idx_ns = np.arange(len(F2_ns))
        valid_ns = np.abs(err_ns) < 1e3

    stats("SRP ON", err)
    if have_nsrp:
        stats("SRP OFF", err_ns)

    fig, axes = plt.subplots(2, 1, figsize=(14, 10))

    # --- верх: F vs obs ---
    ax = axes[0]
    ax.plot(idx[valid], F2[valid], '.', ms=1.5, alpha=0.5,
            color='blue', label='F2 (SRP ON)')
    ax.plot(idx[valid], obs[valid], '.', ms=1.5, alpha=0.5,
            color='green', label='obs')
    if have_nsrp:
        ax.plot(idx_ns[valid_ns], F2_ns[valid_ns], '.', ms=1.5, alpha=0.4,
                color='orange', label='F2 (SRP OFF)')
    ax.set_ylabel('Частота, Гц')
    ax.set_title('Сравнение ramped two-way doppler')
    ax.legend()
    ax.grid(True, alpha=0.3)

    # --- низ: невязки ---
    ax = axes[1]
    ax.plot(idx[valid], err[valid], '.', ms=2, alpha=0.55,
            color='blue', label='SRP ON')
    if have_nsrp:
        ax.plot(idx_ns[valid_ns], err_ns[valid_ns], '.', ms=2, alpha=0.45,
                color='orange', label='SRP OFF')
    ax.axhline(0, color='k', lw=0.5)
    ax.set_xlabel('Индекс наблюдения')
    ax.set_ylabel('Погрешность F − obs, Гц')
    ax.set_title('Невязки доплера')
    ax.legend()
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig('doppler_error_raw.png', dpi=200)
    print("\nsaved doppler_error_raw.png")


if __name__ == '__main__':
    main()