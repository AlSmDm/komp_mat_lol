import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

def plot_model_orbit(t, pos, ref_pos):
    fig = plt.figure(figsize=(15, 12))
    ax = fig.add_subplot(projection="3d")

    ax.plot(pos[:, 0], pos[:, 1], pos[:, 2], label="Модель")
    ax.plot(ref_pos[:, 0], ref_pos[:, 1], ref_pos[:, 2], label="Референс", linestyle="--")
    ax.scatter(0, 0, 0, color='darkorange', s=200, marker='o', edgecolors='black', label='Меркурий')

    max_range = np.array([pos[:, 0].max() - pos[:, 0].min(), pos[:, 1].max() - pos[:, 1].min(), pos[:, 2].max() - pos[:, 2].min()]).max() / 2.0
    mid_x = (pos[:, 0].max() + pos[:, 0].min()) * 0.5
    mid_y = (pos[:, 1].max() + pos[:, 1].min()) * 0.5
    mid_z = (pos[:, 2].max() + pos[:, 2].min()) * 0.5
    ax.set_xlim(mid_x - max_range, mid_x + max_range)
    ax.set_ylim(mid_y - max_range, mid_y + max_range)
    ax.set_zlim(mid_z - max_range, mid_z + max_range)

    ax.set_xlabel("x, (км)")
    ax.set_ylabel("y, (км)")
    ax.set_zlabel("z, (км)")
    ax.set_title("Сравнение вычисленной моделью траектории MESSENGER", fontsize=30)

    plt.grid(True)
    plt.legend()

    plt.savefig("results/model_orbit.png", dpi=300)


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

    plt.savefig("results/model_error.png", dpi=300)

if __name__ == "__main__":
    df = pd.read_csv("results/model_summary.csv")

    t = df["minutes"].to_numpy()
    pos = np.column_stack([df[let].to_numpy() for let in ["x", "y", "z"]])
    ref_pos = np.column_stack([df[let].to_numpy() for let in ["ref_x", "ref_y", "ref_z"]])
    vel = np.column_stack([df[let].to_numpy() for let in ["vx", "vy", "vz"]])
    ref_vel = np.column_stack([df[let].to_numpy() for let in ["ref_vx", "ref_vy", "ref_vz"]])

    pos_err = np.linalg.norm(pos - ref_pos, axis=1)
    vel_err = np.linalg.norm(vel - ref_vel, axis=1)

    print(f"Cредняя погрешность положения = {np.mean(pos_err):.9f} км")
    print(f"RMS положения = {np.sqrt((pos_err.T @ pos_err) / pos_err.shape[0]):.9f} км")
    print(f"Наибольшая погрешность положения = {np.max(np.abs(pos_err)):.9f} км")
    print(f"Cредняя погрешность скорости = {np.mean(vel_err):.9f} км/с")
    print(f"RMS = {np.sqrt((vel_err.T @ vel_err) / vel_err.shape[0]):.9f} км/с")
    print(f"Наибольшая погрешность скорости = {np.max(np.abs(vel_err)):.9f} км/с")

    plot_model_orbit(t, pos, ref_pos)
    plot_comparison_model(t, pos_err, vel_err)