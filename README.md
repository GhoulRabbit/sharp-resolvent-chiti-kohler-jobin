# Sharp stability for Chiti, Kohler–Jobin and resolvent inequalities

Zirun Nie · Qiuzhen College, Tsinghua University · Version 2.0, 26 December 2026

[Paper](paper.pdf) · [XeLaTeX source](paper.tex) · [First edition](https://github.com/GhoulRabbit/sharp-resolvent-chiti-kohler-jobin/tree/v1.0) · [Checksums](SHA256SUMS)

We determine the sharp resolvent stability ranges for fixed volume and fixed torsional rigidity, all deficit powers at fixed torsion below half a derivative, and the optimal Chiti powers.

## The fixed-torsion problem

The [two original questions](https://arxiv.org/pdf/2504.13053#page=17) concern the volume constraint. For the Kohler–Jobin deficit at fixed torsional rigidity, [Amato and coauthors](https://arxiv.org/pdf/2610.31063#page=4) proved a fourth-power estimate on bounded data with target L². The first edition obtained the optimal quadratic power there. Version 2 determines the full quadratic range and gives the optimal powers, including zero rates and unbounded norms, for all input indices below half a derivative in the target. Theorem 1.3 and Sections 10 and 11 give the statements, upper bounds and examples.

## Verification

Run XeLaTeX until cross-references stabilize. The manuscript uses Times New Roman and TeX Gyre Termes Math. The [verification notes](VERIFICATION.md) describe source comparisons, [checks.py](checks.py) and the [recorded results](results.txt), including the additional exponent checks and exact radial solutions on three-dimensional annuli. The mathematical proofs are in the paper. This edition does not include a Lean formalization.

## Problem and version links

[Allen, Kriventsov and Neumayer, Section 5.3, Questions Q2 and Q3](https://arxiv.org/pdf/2504.13053#page=17) · [Paper page](https://ghoulrabbit.github.io/sharp-resolvent-chiti-kohler-jobin/) · [Version 2.0](https://github.com/GhoulRabbit/sharp-resolvent-chiti-kohler-jobin/tree/v2.0) · [Citation](CITATION.cff)

Which data Lᵖ and targets Hˢ give quadratic resolvent stability at fixed volume or fixed torsional rigidity? What are the optimal powers outside the quadratic range at fixed torsion? For s ≥ 0 both quadratic estimates require s < 1/2. At fixed volume the remaining condition is n/p + s ≤ 2, strict in the plane. At fixed torsion it is n/p + s ≤ 1. We determine every optimal deficit power for fixed torsion and 0 ≤ s < 1/2, including the transition at p = 24/(23+2s) in dimension three. The sharp power for Chiti stability is max{2,q}, also for p = ∞.

平方误差受亏损控制时都要求 0≤s<1/2。固定体积还要求 n/p+s≤2，二维取严格不等式。固定扭转刚度则恰好要求 n/p+s≤1。第 2 版还确定了固定扭转刚度下全部输入指数的最优亏损幂。三维的内部小孔与远处小连通分支在 p=24/(23+2s) 处交换主导地位。Chiti 不等式的最优稳定性幂为 max{2,q}。

Zirun Nie. Sharp stability for Chiti, Kohler–Jobin and resolvent inequalities. Preprint, version 2.0, 26 December 2026. https://github.com/GhoulRabbit/sharp-resolvent-chiti-kohler-jobin/tree/v2.0
