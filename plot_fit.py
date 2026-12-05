#!/usr/bin/env python3
import argparse, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def parse_log(path):
    rms, deltas, beta = [], [], []
    with open(path, "r", encoding="utf-8") as f:
        lines = f.read().splitlines()
    i = 0
    while i < len(lines) and not lines[i].startswith("#"): i += 1
    i += 1
    while i < len(lines) and not lines[i].startswith("#"):
        s = lines[i].strip()
        if s: rms.append(float(s.split()[1]))
        i += 1
    while i < len(lines) and (not lines[i].strip() or lines[i].startswith("#")):
        i += 1
    while i < len(lines) and not lines[i].startswith("#"):
        s = lines[i].strip()
        if s:
            p = s.split()
            deltas.append([float(x) for x in p[1:7]])
        i += 1
    while i < len(lines) and not lines[i].strip(): i += 1
    while i < len(lines) and not lines[i].startswith("#"):
        s = lines[i].strip()
        if s:
            try: beta.append(float(s))
            except ValueError: pass
        i += 1
    return {
        "rms": np.asarray(rms),
        "deltas": np.asarray(deltas) if deltas else None,
        "beta": np.asarray(beta[:6]) if len(beta) >= 6 else None,
    }


def shade_gaps(ax, t, r, color="gray", alpha=0.15, label="no signal"):
    nan_mask = np.isnan(r)
    if not nan_mask.any(): return
    idx = np.where(nan_mask)[0]
    groups = np.split(idx, np.where(np.diff(idx) > 1)[0] + 1)
    for k, g in enumerate(groups):
        ax.axvspan(t[g[0]], t[g[-1]], color=color, alpha=alpha,
                   label=label if k == 0 else None)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prefix", default="fit")
    ap.add_argument("--dir", default=".")
    ap.add_argument("--out", default=None)
    ap.add_argument("--show", action="store_true")
    args = ap.parse_args()

    log_path = os.path.join(args.dir, args.prefix + "_log.txt")
    res_path = os.path.join(args.dir, args.prefix + "_residuals.txt")
    out_path = args.out or os.path.join(args.dir, args.prefix + "_plot.png")
    for p in (log_path, res_path):
        if not os.path.isfile(p):
            sys.exit(f"не найден файл: {p}")

    log = parse_log(log_path)
    data = np.loadtxt(res_path, comments="#", ndmin=2)
    t_days, residual = data[:, 0], data[:, 1]

    fig, axes = plt.subplots(3, 1, figsize=(10, 10), constrained_layout=True)

    # 1) RMS
    ax = axes[0]
    if log["rms"].size:
        iters = np.arange(len(log["rms"]))
        ax.semilogy(iters, log["rms"], "o-", color="C0", lw=1.5, ms=5)
        for x, y in zip(iters, log["rms"]):
            ax.annotate(f"{y:.3g}", (x, y), textcoords="offset points",
                        xytext=(0, 6), ha="center", fontsize=8)
        ax.set_ylabel("RMS, Гц")
        ax.set_title("Сходимость МНК")
        ax.grid(True, which="both", alpha=0.3)
    else:
        ax.text(0.5, 0.5, "ни одной успешной итерации",
                ha="center", va="center", transform=ax.transAxes)

    # 2) δβ
    ax = axes[1]
    if log["deltas"] is not None and log["deltas"].size:
        d = log["deltas"]
        iters = np.arange(len(d))
        dp = np.linalg.norm(d[:, 0:3], axis=1)
        dv = np.linalg.norm(d[:, 3:6], axis=1)
        ax.semilogy(iters, np.maximum(dp, 1e-16), "o-", color="C2",
                    lw=1.5, ms=5, label=r"$\|\delta r_0\|$, км")
        ax.semilogy(iters, np.maximum(dv, 1e-16), "s-", color="C3",
                    lw=1.5, ms=5, label=r"$\|\delta v_0\|$, км/с")
        ax.legend(fontsize=9)
        ax.set_ylabel("Норма шага")
        ax.set_title("Шаг Гаусса–Ньютона")
        ax.grid(True, which="both", alpha=0.3)
    else:
        ax.text(0.5, 0.5, "нет данных",
                ha="center", va="center", transform=ax.transAxes)

    # 3) Невязки с закраской пропусков
    ax = axes[2]
    ax.axhline(0.0, color="k", lw=0.6, alpha=0.5)
    valid = ~np.isnan(residual)
    ax.plot(t_days[valid], residual[valid], ".", color="C4", ms=4)
    shade_gaps(ax, t_days, residual)
    rms_txt = (f"{log['rms'][-1]:.3g} Гц"
               if log["rms"].size else "n/a")
    ax.set_xlabel("Время от первого наблюдения, сут")
    ax.set_ylabel("F2 − obs, Гц")
    ax.set_title(f"Невязки (финал), RMS = {rms_txt};  "
                 f"серые полосы — потеря связи / ошибки модели")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="best", fontsize=9)

    if log["beta"] is not None:
        b = log["beta"]
        txt = (f"β_final: r0=({b[0]:.6e}, {b[1]:.6e}, {b[2]:.6e}) км;  "
               f"v0=({b[3]:.6e}, {b[4]:.6e}, {b[5]:.6e}) км/с")
        fig.text(0.01, 0.005, txt, fontsize=8, family="monospace", va="bottom")

    if args.show:
        plt.show()
    else:
        fig.savefig(out_path, dpi=140)
        print(f"сохранено: {out_path}")


if __name__ == "__main__":
    main()