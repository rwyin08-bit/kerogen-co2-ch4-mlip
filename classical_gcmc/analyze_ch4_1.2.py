#!/usr/bin/env python3
"""
CH4 等温线 @1.2 g/cm3 的定量分析：Langmuir 拟合 + 与 Li2018 实验对比。
实验模型：Li 2018 n0=0.428 mmol/g, PL=4.0 MPa（假定）=> q = n0*P/(PL+P)。
"""
import numpy as np

# 新 1.2 g/cm3 经典 CH4 等温线 (P MPa, q mmol/g)
P = np.array([0.1, 4.371428571, 8.642857143, 12.91428571,
              17.18571429, 21.45714286, 25.72857143, 30.0])
q = np.array([0.00855466, 0.10551180, 0.12589239, 0.13113039,
              0.15266601, 0.15532698, 0.16680201, 0.17825326])

# 旧 1.035 g/cm3 等温线
q_old = np.array([0.08390160, 0.82260959, 1.00046403, 1.07184618,
                  1.17458893, 1.20601438, 1.22691124, 1.26845025])

n0, PL = 0.428, 4.0
q_exp = n0 * P / (PL + P)

print("=== 实验 Li2018 (n0=0.428, PL=4.0) vs 经典 CH4 ===")
print(f"{'P MPa':>8} {'q_exp':>9} {'q_1.2':>9} {'ratio1.2':>9} {'q_1.035':>9} {'ratio1.035':>11}")
for i in range(len(P)):
    print(f"{P[i]:8.2f} {q_exp[i]:9.4f} {q[i]:9.4f} {q[i]/q_exp[i]:9.3f} "
          f"{q_old[i]:9.4f} {q_old[i]/q_exp[i]:11.3f}")

print("\n=== 平均偏差 (mean |sim-exp|/exp) ===")
print(f"1.2  g/cm3: {np.mean(np.abs(q-q_exp)/q_exp)*100:.1f}%")
print(f"1.035g/cm3: {np.mean(np.abs(q_old-q_exp)/q_exp)*100:.1f}%")

print("\n=== RMSE (mmol/g) ===")
print(f"1.2  g/cm3: {np.sqrt(np.mean((q-q_exp)**2)):.4f}")
print(f"1.035g/cm3: {np.sqrt(np.mean((q_old-q_exp)**2)):.4f}")

# Langmuir fit: q = qm * b*P / (1 + b*P)
# 线性化 Lineweaver-Burk: 1/q = (1/qm) + (1/(qm*b)) * (1/P)
def lang(P, qm, b):
    return qm * b * P / (1.0 + b * P)

invP = 1.0 / P
invq = 1.0 / q
A = np.vstack([np.ones_like(invP), invP]).T
coef, _, _, _ = np.linalg.lstsq(A, invq, rcond=None)
qm = 1.0 / coef[0]
b = coef[0] / coef[1]
resid = q - lang(P, qm, b)
ss_res = np.sum(resid**2)
ss_tot = np.sum((q - np.mean(q))**2)
r2 = 1 - ss_res/ss_tot
print("\n=== Langmuir 拟合 (1.2 g/cm3, Lineweaver-Burk) ===")
print(f"q_m = {qm:.4f} mmol/g,  b = {b:.4f} MPa^-1,  R^2 = {r2:.4f}")
print(f"实验 n0 = {n0:.3f},  q_m/n0 = {qm/n0:.3f}  ({(qm/n0-1)*100:+.1f}%)")

# Henry 常数 K_H = qm*b (mmol/g/MPa)，低压区
KH = qm * b
print(f"\n=== Henry 常数 ===")
print(f"经典 K_H = qm*b = {KH:.4f} mmol/g/MPa")
print(f"实验  K_H = n0/PL = {n0/PL:.4f} mmol/g/MPa")
print(f"比值 经典/实验 = {KH/(n0/PL):.3f}")

# Q_st 相关：Widom 已得 Q_st0 = 22.88 kJ/mol (1.2), 21.7 (1.035)
Qst12, Qst1035 = 22.88, 21.7
print(f"\n=== 零覆盖等量吸附热 Q_st0 ===")
print(f"经典(1.2)   = {Qst12:.2f} kJ/mol")
print(f"经典(1.035) = {Qst1035:.2f} kJ/mol")
print(f"实验窗口     = 12-20 kJ/mol (Rexer 19.2)")
