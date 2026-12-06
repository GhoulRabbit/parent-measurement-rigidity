# Rigidity of optimal parent measurements for binary qubit observables

Zirun Nie · Qiuzhen College, Tsinghua University · 6 December 2026 · Version 1.0

[Paper (PDF)](paper.pdf) · [Paper page](https://ghoulrabbit.github.io/parent-measurement-rigidity/) · [TeX source](paper.tex)

## How many outcomes does one device need to simulate several binary qubit measurements, and when is the optimal parent unique?

For unbiased binary qubit measurements, equality in the mean-width visibility bound holds exactly for zonoid target hulls. At equality the entire oriented direction distribution is fixed and the effect densities have rank one. A zonotope with m distinct generating lines needs exactly 2m outcomes. The four equally spaced azimuths at one interior latitude require six outcomes at critical visibility. Near equality the paper bounds each spherical-harmonic moment of the parent.

Zhang, Zhang and Chitambar study the outcome cost of simulating noisy spin measurements. Grinko and Uola give compatibility tests for finite families. This paper asks which oriented parent laws can attain the mean-width bound and how those laws behave near equality. [Zhang, Zhang and Chitambar, Cost of simulating entanglement in steering scenarios](https://arxiv.org/abs/2302.09060) · [Grinko and Uola, Compatibility of binary qubit measurements](https://doi.org/10.1103/vv1h-5mf9).

## 多个量子比特测量能共用一台装置吗？模拟四种自旋测量最少需要几种读数？

在相容性的临界噪声下，同一内纬圈上四个方位角等距的测量可以共用一台装置，最少需要六种读数。每次取得一个读数，再按选定的测量规则转成正或负，即可对任意输入态重现所需统计。一般结果刻画平均宽度上界何时取等，以及此时母测量的有向分布和最少结果数。

## Verification

Python 3 with NumPy and SciPy. The script checks 15 linear programs, 3,615 support-function identities, 33 exact multipliers and 39 perturbed harmonic moments. Run `python verify.py`. [Script](verify.py) · [Recorded output](verification.txt). Version 1.0 contains the mathematical proofs and finite checks. Lean formalization and external peer review are pending.

PDF SHA-256 `8df61b2226bfd88921aed2a0b96872963de86d15eaf19c5e0adc62b8d65de86e`.

## Citation

Zirun Nie. Rigidity of optimal parent measurements for binary qubit observables. Preprint, version 1.0, 6 December 2026. https://ghoulrabbit.github.io/parent-measurement-rigidity/
