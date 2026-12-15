#!/usr/bin/env python3
"""
Построение графиков по результатам обратной подгонки орбиты MESSENGER.

Ожидаемые входные файлы в текущей директории:
    fit_iter_0_residuals.csv, fit_iter_1_residuals.csv, ...
        заголовок: t3_et,residual
    fit_summary.txt
        заголовок: iter rms factor dx0 dy0 dz0 dvx0 dvy0 dvz0

Запуск:
    python3 plot_fit.py
    python3 plot_fit.py --dir path/to/results
    python3 plot_fit.py --last-only      # только первая и последняя итерация
    python3 plot_fit.py --iters 0,3,5,9  # конкретные итерации
"""

import argparse
import glob
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")     # без GUI; поменяйте на TkAgg, если нужен интерактив
import matplotlib.pyplot as plt


# --------------------------------------------------------------------------
# Загрузка
# --------------------------------------------------------------------------

def load_residuals(path):
    """Читает CSV с двумя колонками: t3_et, residual."""
    t, r = [], []
    with open(path, "r") as f:
        header = f.readline()  # пропускаем заголовок
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split(",")
            if len(parts) < 2:
                continue
            t.append(float(parts[0]))
            r.append(float(parts[1]))
    return np.asarray(t), np.asarray(r)


def load_summary(path):
    """
    Читает fit_summary.txt.
    Возвращает dict с массивами по итерациям:
        iter, rms, factor, dx(6)
    """
    iters, rms, factor, deltas = [], [], [], []
    with open(path, "r") as f:
        f.readline()  # заголовок
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split()
            if len(parts) < 9:
                continue
            iters.append(int(parts[0]))
            rms.append(float(parts[1]))
            factor.append(float(parts[2]))
            deltas.append([float(x) for x in parts[3:9]])
    return {
        "iter":   np.asarray(iters),
        "rms":    np.asarray(rms),
        "factor": np.asarray(factor),
        "delta":  np.asarray(deltas),  # shape (N, 6)
    }


def find_iterations(directory):
    """Возвращает отсортированный список (iter, path) по fit_iter_*_residuals.csv."""
    pattern = os.path.join(directory, "fit_iter_*_residuals.csv")
    found = []
    for p in glob.glob(pattern):
        m = re.search(r"fit_iter_(\d+)_residuals\.csv", os.path.basename(p))
        if m:
            found.append((int(m.group(1)), p))
    found.sort()
    return found


# --------------------------------------------------------------------------
# Графики
# --------------------------------------------------------------------------

def plot_residuals_all(directory, out, selected=None, t0=None,
                       ylim=None, log_y=False):
    """
    График невязок: время (часы от t0) vs residual.
    Если selected — рисуем только эти итерации, иначе все.
    """
    files = find_iterations(directory)
    if not files:
        print(f"[plot_residuals_all] нет файлов fit_iter_*_residuals.csv в {directory}")
        return

    if selected is not None:
        files = [(i, p) for (i, p) in files if i in selected]
        if not files:
            print(f"[plot_residuals_all] ни одна из выбранных итераций не найдена")
            return

    # t0 — если не задан, берём самое раннее время
    if t0 is None:
        t0 = min(load_residuals(p)[0].min() for _, p in files)

    n = len(files)
    # Если много итераций — рисуем в несколько строк
    if n <= 4:
        fig, axes = plt.subplots(n, 1, figsize=(11, 2.8 * n), sharex=True)
        if n == 1:
            axes = [axes]
    else:
        fig, axes = plt.subplots(n, 1, figsize=(11, 1.8 * n), sharex=True)

    for ax, (it, path) in zip(axes, files):
        t, r = load_residuals(path)
        th = (t - t0) / 3600.0  # часы

        ax.plot(th, r, ".", ms=2, alpha=0.6, color="#1f77b4")
        ax.axhline(0.0, color="k", lw=0.5)
        ax.set_ylabel("residual, Hz")
        rms = np.sqrt(np.mean(r**2))
        ax.set_title(f"iter {it}   N={len(r)}   RMS={rms:.3f} Hz",
                     fontsize=10, loc="left")

        if log_y:
            ax.set_yscale("symlog", linthresh=1e-1)

        if ylim is not None:
            ax.set_ylim(*ylim)

    axes[-1].set_xlabel("time, hours from first obs")
    fig.suptitle("Two-way Doppler residuals: F_model − F_obs",
                 fontsize=12, y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.99))
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"  saved {out}")


def plot_residuals_overlay(directory, out, iters_show=None, t0=None,
                           ylim=None):
    """
    Все (или выбранные) итерации на одних осях — для визуализации сходимости.
    """
    files = find_iterations(directory)
    if not files:
        print(f"[plot_residuals_overlay] нет файлов fit_iter_*_residuals.csv")
        return

    if iters_show is not None:
        files = [(i, p) for (i, p) in files if i in iters_show]

    if t0 is None:
        t0 = min(load_residuals(p)[0].min() for _, p in files)

    fig, ax = plt.subplots(figsize=(12, 5))
    cmap = plt.get_cmap("viridis")
    n = max(1, len(files) - 1)

    for k, (it, path) in enumerate(files):
        t, r = load_residuals(path)
        th = (t - t0) / 3600.0
        color = cmap(k / n)
        ax.plot(th, r, ".", ms=2, alpha=0.5, color=color,
                label=f"iter {it}")

    ax.axhline(0.0, color="k", lw=0.5)
    ax.set_xlabel("time, hours from first obs")
    ax.set_ylabel("residual, Hz")
    ax.set_title("Doppler residuals across iterations")
    ax.legend(markerscale=4, fontsize=8, ncol=2)
    if ylim is not None:
        ax.set_ylim(*ylim)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"  saved {out}")


def plot_rms_vs_iter(summary, out):
    """График RMS по итерациям (log-y)."""
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.semilogy(summary["iter"], summary["rms"], "o-", color="#d62728")
    for x, y in zip(summary["iter"], summary["rms"]):
        ax.annotate(f"{y:.3f}", (x, y),
                    textcoords="offset points", xytext=(0, 6),
                    fontsize=8, ha="center")
    ax.set_xlabel("iteration")
    ax.set_ylabel("RMS, Hz")
    ax.set_title("RMS residual vs iteration")
    ax.grid(True, which="both", alpha=0.3)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"  saved {out}")


def plot_delta_norm(summary, out):
    """График нормы шага по положению и по скорости (log-y)."""
    d = summary["delta"]
    if d.size == 0:
        return
    pos_norm = np.linalg.norm(d[:, :3], axis=1)
    vel_norm = np.linalg.norm(d[:, 3:], axis=1)

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
    it = summary["iter"]

    axes[0].semilogy(it, pos_norm, "o-", color="#1f77b4")
    axes[0].set_xlabel("iteration")
    axes[0].set_ylabel("|Δr|, km")
    axes[0].set_title("Step size in position")
    axes[0].grid(True, which="both", alpha=0.3)

    axes[1].semilogy(it, vel_norm, "o-", color="#2ca02c")
    axes[1].set_xlabel("iteration")
    axes[1].set_ylabel("|Δv|, km/s")
    axes[1].set_title("Step size in velocity")
    axes[1].grid(True, which="both", alpha=0.3)

    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"  saved {out}")


def plot_delta_components(summary, out):
    """6 компонент Δβ по итерациям (положение и скорость — отдельно)."""
    d = summary["delta"]
    if d.size == 0:
        return
    it = summary["iter"]

    labels_pos = ["dx0, km", "dy0, km", "dz0, km"]
    labels_vel = ["dvx0, km/s", "dvy0, km/s", "dvz0, km/s"]

    fig, axes = plt.subplots(1, 2, figsize=(13, 4.5))
    axes[0].axhline(0.0, color="k", lw=0.5)
    for j in range(3):
        axes[0].semilogy(it, np.abs(d[:, j]), "o-", label=labels_pos[j])
    axes[0].set_xlabel("iteration")
    axes[0].set_ylabel("|Δr|, km (log)")
    axes[0].set_title("Position step components")
    axes[0].legend(fontsize=8)
    axes[0].grid(True, which="both", alpha=0.3)

    axes[1].axhline(0.0, color="k", lw=0.5)
    for j in range(3):
        axes[1].semilogy(it, np.abs(d[:, 3 + j]), "o-", label=labels_vel[j])
    axes[1].set_xlabel("iteration")
    axes[1].set_ylabel("|Δv|, km/s (log)")
    axes[1].set_title("Velocity step components")
    axes[1].legend(fontsize=8)
    axes[1].grid(True, which="both", alpha=0.3)

    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"  saved {out}")


def plot_residuals_hist(directory, out, iter_last):
    """Гистограмма невязок последней итерации."""
    path = os.path.join(directory, f"fit_iter_{iter_last}_residuals.csv")
    if not os.path.exists(path):
        return
    _, r = load_residuals(path)

    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.hist(r, bins=80, color="#1f77b4", alpha=0.75, edgecolor="white")
    ax.axvline(0.0, color="k", lw=0.7)
    rms = np.sqrt(np.mean(r**2))
    mean = np.mean(r)
    ax.set_xlabel("residual, Hz")
    ax.set_ylabel("count")
    ax.set_title(f"Histogram of residuals, iter {iter_last} "
                 f"(mean={mean:.3f} Hz, RMS={rms:.3f} Hz)")
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"  saved {out}")


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default=".",
                    help="директория с fit_iter_*.csv и fit_summary.txt")
    ap.add_argument("--out", default="fit_plots",
                    help="директория для сохранения PNG")
    ap.add_argument("--last-only", action="store_true",
                    help="рисовать только iter 0 и последнюю")
    ap.add_argument("--iters", default=None,
                    help="список итераций через запятую, например 0,3,5,9")
    ap.add_argument("--t0", type=float, default=None,
                    help="начальное время для отсчёта, в ET-секундах")
    ap.add_argument("--ylim", type=float, nargs=2, default=None,
                    help="пределы по y для графиков невязок, Гц")
    ap.add_argument("--log-y", action="store_true",
                    help="лог. шкала по y для графиков невязок")
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)

    # разбираемся с набором итераций
    files = find_iterations(args.dir)
    if not files:
        print(f"Ошибка: не найдено fit_iter_*_residuals.csv в {args.dir}")
        sys.exit(1)

    all_iters = [i for i, _ in files]
    last_iter = all_iters[-1]
    print(f"Найдены итерации: {all_iters}")

    if args.iters is not None:
        selected = [int(x) for x in args.iters.split(",")]
    elif args.last_only:
        selected = [all_iters[0], all_iters[-1]]
    else:
        selected = None  # все

    # --- 1. Невязки по времени, отдельные подграфики ---
    plot_residuals_all(args.dir, os.path.join(args.out, "residuals_by_iter.png"),
                       selected=selected, t0=args.t0, ylim=args.ylim,
                       log_y=args.log_y)

    # --- 2. Невязки на одних осях ---
    if selected is not None:
        overlay_iters = set(selected)
    elif len(all_iters) > 6:
        # если много итераций — показываем подмножество
        step = max(1, len(all_iters) // 6)
        overlay_iters = set(all_iters[::step])
        overlay_iters.add(last_iter)
    else:
        overlay_iters = None
    plot_residuals_overlay(args.dir,
                           os.path.join(args.out, "residuals_overlay.png"),
                           iters_show=overlay_iters,
                           t0=args.t0, ylim=args.ylim)

    # --- 3. Гистограмма невязок последней итерации ---
    plot_residuals_hist(args.dir,
                        os.path.join(args.out, "residuals_hist_last.png"),
                        last_iter)

    # --- 4. Сводка ---
    summary_path = os.path.join(args.dir, "fit_summary.txt")
    if os.path.exists(summary_path):
        s = load_summary(summary_path)
        plot_rms_vs_iter(s, os.path.join(args.out, "rms_vs_iter.png"))
        plot_delta_norm(s, os.path.join(args.out, "delta_norm.png"))
        plot_delta_components(s, os.path.join(args.out, "delta_components.png"))

        # текстовый отчёт
        print("\n=== Summary ===")
        print(f"{'iter':>4} {'RMS (Hz)':>12} {'factor':>8} "
              f"{'|Δr| km':>12} {'|Δv| km/s':>14}")
        for i in range(len(s["iter"])):
            it = s["iter"][i]
            rms = s["rms"][i]
            fac = s["factor"][i]
            d = s["delta"][i]
            dr = np.linalg.norm(d[:3])
            dv = np.linalg.norm(d[3:])
            print(f"{it:>4d} {rms:>12.4f} {fac:>8.4g} "
                  f"{dr:>12.4g} {dv:>14.4g}")
    else:
        print(f"\nfit_summary.txt не найден в {args.dir}, "
              f"пропускаю сводные графики")

    print(f"\nГотово. Графики в {args.out}/")


if __name__ == "__main__":
    main()