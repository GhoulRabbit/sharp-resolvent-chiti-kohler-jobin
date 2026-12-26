# Sharp stability for Chiti, Kohler–Jobin and resolvent inequalities

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0, 26 December 2026

[Paper](paper.pdf) · [Source](paper.tex) · [Checksums](SHA256SUMS)

We answer the two resolvent questions of Allen, Kriventsov and Neumayer jointly on the Lebesgue and Sobolev scales and give the optimal stability powers for the Chiti and Kohler–Jobin inequalities.



## Verification

Compile paper.tex with XeLaTeX until the references stabilize. The fonts are Times New Roman and TeX Gyre Termes Math. The paper gives mathematical proofs. This version does not include a Lean formalization.

The [verification notes](VERIFICATION.md) include the source comparisons and a guide to [the finite checks](checks.py). The recorded output is in [results.txt](results.txt).

## Problem and version links

[Allen, Kriventsov and Neumayer, Section 5.3, Questions Q2 and Q3](https://arxiv.org/pdf/2504.13053#page=17) · [Paper page](https://ghoulrabbit.github.io/sharp-resolvent-chiti-kohler-jobin/) · [Version 1.0](https://github.com/GhoulRabbit/sharp-resolvent-chiti-kohler-jobin/tree/v1.0) · [Citation](CITATION.cff)

For which inputs Lᵖ and targets Hˢ is the squared Dirichlet resolvent distance to the ball controlled by the Saint-Venant or Faber-Krahn deficit? For s ≥ 0 one needs exactly s < 1/2 and n/p + s ≤ 2, with strict inequality in the second condition in dimension two. We prove this for the prescribed center and give sharp examples even after optimizing translations. The optimal power for Chiti stability is max{2,q}, including p = ∞. For Kohler–Jobin resolvent stability the power is two.

圣维南亏损控制狄利克雷解算子从 Lᵖ 到 Hˢ 的误差平方，当且仅当 0≤s<1/2 且 n/p+s≤2，二维须将后一式改为严格不等式。同样的范围适用于 Faber–Krahn 亏损。Chiti 反向 Hölder 不等式的最优稳定性幂为 max{2,q}，Kohler–Jobin 解算子稳定性幂为 2。

Zirun Nie. Sharp stability for Chiti, Kohler–Jobin and resolvent inequalities. Preprint, version 1.0, 26 December 2026. https://github.com/GhoulRabbit/sharp-resolvent-chiti-kohler-jobin/tree/v1.0
