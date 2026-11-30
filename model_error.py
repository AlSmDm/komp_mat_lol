import matplotlib.pyplot as plt

def read_comparison(filename):
    t, pos_err, vel_err = [], [], []
    with open(filename, 'r') as f:
        lines = f.readlines()
        for x in lines:
            x = x.strip().split()
            t.append(float(x[0]))
            pos_err.append(float(x[1]))
            vel_err.append(float(x[2]))
        f.close()
    return t, pos_err, vel_err

def plot_comparison_model(t, pos_err, vel_err):
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(15, 12))

    ax1.plot(t, pos_err, label='pos', color='blue')
    ax1.set_ylabel("|dr|, км")
    ax1.set_xlabel("Время, мин")
    ax1.set_title('Сравнение вычисленной позиции Messenger')
    ax1.grid()
    ax1.legend()

    ax2.plot(t, vel_err, label='vel', color='red')
    ax2.set_ylabel("|dv|, км/с")
    ax2.set_xlabel("Время, мин")
    ax2.set_title('Сравнение вычисленной скорости Messenger')
    ax2.grid()
    ax2.legend()

    plt.savefig("error_graphic.png", dpi=300)

if __name__ == "__main__":
    plot_comparison_model(*read_comparison('model comparison.txt'))