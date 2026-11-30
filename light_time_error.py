import numpy as np
import matplotlib.pyplot as plt

def read_times_file(path):
    data = []
    with open(path, 'r') as f:
        for line in f:
            parts = line.split()
            if len(parts) in (4, 5):
                data.append(list(map(float, parts)))
    return np.array(data)

def main():
    file1 = "light time comparison.txt"
    file2 = "files/lt_4.txt"

    my_times = read_times_file(file1)
    ref_times = read_times_file(file2)

    N = min(len(my_times), len(ref_times))
    my_times = my_times[:N]
    ref_times = ref_times[:N]

    my_t32, my_t21 = my_times[:, 1], my_times[:, 2]
    ref_t32, ref_t21 = ref_times[:, 1], ref_times[:, 2]
    err_t32 = my_t32 - ref_t32
    err_t21 = my_t21 - ref_t21

    mean_err_t32 = np.mean(err_t32)
    mean_err_t21 = np.mean(err_t21)

    print(f"t3 - t2: средняя погрешность    = {mean_err_t32:.9f} с")
    print(f"t3 - t2: наибольшая погрешность = {np.max(np.abs(err_t32)):.9f} с")
    print(f"t2 - t1: средняя погрешность    = {mean_err_t21:.9f} с")
    print(f"t2 - t1: наибольшая погрешность = {np.max(np.abs(err_t21)):.9f} с")

    idx = np.arange(N)
    fig, axes = plt.subplots(2, 1, figsize=(12, 10))
    ax = axes[0]
    ax.plot(idx, my_t32, label='t3 - t2 (вычисленное)')
    ax.plot(idx, ref_t32, '--', label='t3 - t2 (референс)')
    ax.plot(idx, my_t21, label='t2 - t1 (вычисленное)')
    ax.plot(idx, ref_t21, '--', label='t2 - t1 (референс)')
    ax.set_ylabel('Интервал, с')
    ax.set_title('Сравнение интервалов light time')
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)

    ax = axes[1]
    ax.plot(idx, err_t32, label='t3 - t2')
    ax.plot(idx, err_t21, label='t2 - t1')
    ax.set_ylabel('Погрешность, с')
    ax.set_title('Погрешности интервалов light time')
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)
    #
    # ax = axes[2]
    # ax.hist(err_t32, bins=50, alpha=0.6, label='Δt32')
    # ax.hist(err_t21, bins=50, alpha=0.6, label='Δt21')
    # ax.set_xlabel('Погрешность, с')
    # ax.set_ylabel('Частота')
    # ax.set_title('Распределение погрешностей')
    # ax.legend(fontsize=8)
    # ax.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig('light_time_error.png', dpi=300)


if __name__ == '__main__':
    main()