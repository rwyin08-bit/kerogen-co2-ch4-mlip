#!/usr/bin/env python3
"""
三方对照：MLIP vs 经典力场 vs 实验（CH4 吸附等温线）。

把三条等温线插值到公共压力网格，输出：
  - RMSE（各 vs 实验）
  - 逐压力点相对偏差
  - 可选对比图（需 matplotlib）

用法：
  python three_way_compare.py \
      --mlip mlip_CH4_T333.csv --classical classical_CH4_T333.csv \
      --exp data/experimental/CH4_isotherm_reference.csv
"""

import argparse
import csv
import numpy as np


def _read_text_lines(path):
    """读文本行，utf-8 优先，回退 gbk（Windows 中文环境）。"""
    with open(path, "rb") as f:
        data = f.read()
    for enc in ("utf-8", "gbk"):
        try:
            return data.decode(enc).splitlines()
        except UnicodeDecodeError:
            continue
    return data.decode("utf-8", errors="replace").splitlines()


def load_iso(path):
    lines = [ln for ln in _read_text_lines(path)
             if ln.strip() and not ln.strip().startswith("#")]
    if not lines:
        raise ValueError(f"无数据：{path}")
    reader = csv.reader(lines)
    header = [h.strip() for h in next(reader)]

    def col(*names):
        for n in names:
            for i, h in enumerate(header):
                if h.lower() == n.lower():
                    return i
        return None

    iP = col("P_MPa", "pressure_MPa")
    iq = col("loading_mmol_g", "loading_mol_uc")
    if iP is None or iq is None:
        raise ValueError(f"找不到列 P_MPa/loading_mmol_g，表头={header}")
    P, q = [], []
    for row in reader:
        if len(row) <= max(iP, iq):
            continue
        try:
            p, v = float(row[iP]), float(row[iq])
        except (ValueError, IndexError):
            continue
        P.append(p); q.append(v)
    P, q = np.array(P, float), np.array(q, float)
    order = np.argsort(P)
    return P[order], q[order]


def interp_common(P_ref, P, q):
    """把 (P, q) 插值到 P_ref 网格。"""
    return np.interp(P_ref, P, q)


def rmse(a, b):
    return np.sqrt(np.mean((a - b) ** 2))


def main():
    try:
        import sys
        sys.stdout.reconfigure(encoding="utf-8")
        sys.stderr.reconfigure(encoding="utf-8")
    except Exception:
        pass
    ap = argparse.ArgumentParser()
    ap.add_argument("--mlip", default=None,
                    help="MLIP 等温线 CSV（可选；缺省做经典 vs 实验两方对比）")
    ap.add_argument("--classical", required=True)
    ap.add_argument("--exp", required=True)
    ap.add_argument("--plot", action="store_true", help="画对比图")
    args = ap.parse_args()

    P_e, q_e = load_iso(args.exp)
    P_c, q_c = load_iso(args.classical)
    has_mlip = args.mlip is not None
    P_m = q_m = None
    if has_mlip:
        P_m, q_m = load_iso(args.mlip)

    lo = max(P_e.min(), P_c.min())
    hi = min(P_e.max(), P_c.max())
    if has_mlip:
        lo = max(lo, P_m.min()); hi = min(hi, P_m.max())
    P_grid = np.linspace(lo, hi, 30)
    qe = interp_common(P_grid, P_e, q_e)
    qc = interp_common(P_grid, P_c, q_c)
    qm = interp_common(P_grid, P_m, q_m) if has_mlip else None

    if has_mlip:
        print(f"{'P(MPa)':>8} {'exp':>9} {'MLIP':>9} {'class':>9} {'MLIP%dev':>9} {'class%dev':>9}")
        for p, e, m, c in zip(P_grid, qe, qm, qc):
            dm = 100 * (m - e) / e if e > 0 else float("nan")
            dc = 100 * (c - e) / e if e > 0 else float("nan")
            print(f"{p:8.2f} {e:9.3f} {m:9.3f} {c:9.3f} {dm:9.1f} {dc:9.1f}")
    else:
        print(f"{'P(MPa)':>8} {'exp':>9} {'class':>9} {'class%dev':>9}")
        for p, e, c in zip(P_grid, qe, qc):
            dc = 100 * (c - e) / e if e > 0 else float("nan")
            print(f"{p:8.2f} {e:9.3f} {c:9.3f} {dc:9.1f}")

    print("\n=== 汇总 ===")
    print(f"经典   vs 实验 RMSE = {rmse(qc, qe):.4f} mmol/g")
    print(f"经典 平均 |偏差| = {np.nanmean(np.abs((qc-qe)/qe))*100:.1f}%")
    if has_mlip:
        print(f"MLIP   vs 实验 RMSE = {rmse(qm, qe):.4f} mmol/g")
        print(f"MLIP   vs 经典  RMSE = {rmse(qm, qc):.4f} mmol/g")
        print(f"MLIP 平均 |偏差| = {np.nanmean(np.abs((qm-qe)/qe))*100:.1f}%")

    if args.plot:
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
        except ImportError:
            print("[WARN] 未安装 matplotlib，跳过绘图")
            return
        plt.plot(P_e, q_e, "ko", label="Experiment")
        plt.plot(P_grid, qc, "b--", label="Classical FF")
        if has_mlip:
            plt.plot(P_grid, qm, "r-", label="MLIP")
        plt.xlabel("Pressure (MPa)")
        plt.ylabel("Loading (mmol/g)")
        plt.legend()
        plt.tight_layout()
        out = "three_way_compare.png"
        plt.savefig(out, dpi=150)
        print(f"[OK] 图已保存 {out}")


if __name__ == "__main__":
    main()
