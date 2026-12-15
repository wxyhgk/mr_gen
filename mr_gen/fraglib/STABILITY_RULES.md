# 片段和连接方式的稳定性规则（按文献）

代码在 `stability.py`，`assemble.py` 默认就用（关掉：`--no-stability`；只留分数 ≥ x 的：`--min-stab x`）。

分数从 0 起算，越高越好。**分值大小是我按证据强弱定的，不是文献给的数。**
"推断"表示文献没直接这么说，是我从文献结论往下推的。

## 直接扔掉（ban）

| 规则 | 理由 | 出处 |
|---|---|---|
| 芳基氧膦 C–P(=O) | C–P 键在带电态、激发态下容易断，是降解的起始步；T1 态 P–C 键会解离；DPEPO 这类磷氧主体被综述称为不稳定 | R1, R2, R3 |
| 吖啶类给体的环外 C–N（DMAC、螺吖啶、N-芳基吖啶） | BDE−E_T1 约 0.9 eV（咔唑约 1.5 eV）；DMAC-TRZ 器件 LT97 0.63 h，SpiroAC-Trz 0.1 h | R4, R5 |
| 两个伸出平面的大基团挂在相邻芳碳上 | 我们自己的 UFF 计算：甲基顶到苯环，多出约 20 kcal/mol 张力 | 本项目 |

## 扣分（penalty）

| 规则 | 分值 | 理由 | 出处 |
|---|---|---|---|
| 芳基砜 C–S（含砜桥） | −2 /个 | T1 态 S–C 键容易解离；DMAC-DPS 的薄弱键是 C–S | R2, R4 |
| 外挂二芳胺（DPA） | −1.5 /个 | 环外 C–N 薄弱；挂在 MR 核上会让环化降解能垒低 2.7 kcal/mol | R4, R6 |
| 吩噁嗪 / 吩噻嗪的环外 C–N | −1 /个 | 环胺里最稳（PXZ-TRZ LT97 35 h，PTZ 2.5 h），但仍是 C–N，且是强给体（推断） | R5, R6 |
| 外挂咔唑的环外 C–N | −0.5 /个 | BDE−E_T1 约 1.5 eV；LUMO 落在咔唑上时负离子态 C–N 很弱（0.73–0.75 eV，挪走 LUMO 后 2.22 eV） | R4, R7 |
| 苄位 C–H（芳环上的 CH3 / CH2 / CH，桥头 CH 不算） | −1 /个，最多 −2 | 同一主体：CH3 版半衰期 0.2 h，CD3 版 1.0 h，tBu 版 4.5 h | R8 |
| 全氘苄位（CD3） | −0.3 /个 | 比 CH3 好约 5 倍，但不如 tBu | R8 |
| N 上吊着的苯环两个邻位都空着 | −0.5 /个，最多 −1.5 | MR 核被氧化后和旁边苯环成键环化是主要降解途径；大位阻能挡（具体是哪个苯环：推断） | R6 |

## 加分（bonus，总加分封顶 +1.5）

| 规则 | 分值 | 理由 | 出处 |
|---|---|---|---|
| 芳环 C–D | +0.05 /个 | 主体氘代咔唑 LT90 提高 1.4–1.6 倍；对 MR 发光体本身只有约 +20%（KIE 约 1.1） | R6, R9 |
| MR 核里 O 换成 S | +0.5 | 同一骨架 S 版 LT50 39 h，是 O 版的 3.3 倍（只有这一个例子） | R10 |

## 只标记，不加不减（没查到器件寿命证据）

- 含 Se：kRISC 快（2.0×10⁶ s⁻¹），没读到寿命数据（R11）
- 核外三配位硼（BMes2 基团、B-Mes 桥）：没读到
- SF5：没读到
- 含 Si：综述说硅基提高主体极化子稳定性（R3），没读到 C–Si 断键证据

## 出处

- R1 Lin, Qiao, Duan, Li, Qiu. Achilles Heels of Phosphine Oxide Materials for OLEDs. *J. Phys. Chem. C* 2012, 116, 19451. doi:10.1021/jp305415x
- R2 Li, Hong, Scarpaci, He, …, Brédas. Chemical Stabilities of the Lowest Triplet State in Aryl Sulfones and Aryl Phosphine Oxides Relevant to OLED Applications. *Chem. Mater.* 2019, 31(5). doi:10.1021/acs.chemmater.8b04235
- R3 Tankelevičiūtė, Samuel, Zysman-Colman. The Blue Problem: OLED Stability and Degradation Mechanisms. *J. Phys. Chem. Lett.* 2024, 15, 1034. doi:10.1021/acs.jpclett.3c03317
- R4 Meng, …, Qiao. Longevity gene responsible for robust blue organic materials employing TADF. *Nat. Commun.* 2023. doi:10.1038/s41467-023-39697-7
- R5 Hwang, …, You. Conformation-dependent degradation of TADF materials bearing cycloamino donors. *Commun. Chem.* 2020, 3, 53. doi:10.1038/s42004-020-0303-4
- R6 Jhun, …, Baik, You. The degradation mechanism of multi-resonance TADF materials. *Nat. Commun.* 2025, 16, 392. doi:10.1038/s41467-024-55620-0
- R7 Berenis, …, Kazlauskas. Balancing charge transport and C–N bond strength in stability-oriented host design for blue TADF-OLEDs. *J. Mater. Chem. C* 2026. doi:10.1039/d5tc04350f
- R8 Tsuji, Mitsui, Nakamura. The hydrogen/deuterium isotope effect of the host material on the lifetime of OLEDs. *Chem. Commun.* 2014. doi:10.1039/c4cc05108d
- R9 Yuan, …, Duan. High-efficiency and long-lifetime deep-blue phosphorescent OLEDs using deuterated exciplex-forming host. *Nat. Commun.* 2025, 16, 4446. doi:10.1038/s41467-025-59583-8
- R10 Ochi, …, Hatakeyama. Improving the TADF properties of deep-blue multiple-resonance emitters by strategic oxygen–sulfur replacement. *Mater. Horiz.* 2025. doi:10.1039/d5mh01353d
- R11 Hu, …. Efficient selenium-integrated TADF OLEDs with reduced roll-off. *Nat. Photon.* 2022, 16, 803. doi:10.1038/s41566-022-01083-y

## 还没覆盖的

- 没读到全文的：纯碳氢主体综述（Poriel 等）、"Negative Charge Management" (CCS Chem 2021)，这两篇可能还有更多 BDE 数据。
- 规则只看结构片段，没算每个分子自己的 BDE。R4 建议的做法是算最弱键的 BDE − E_T1，这一步可以接在 xtb/DFT 打分里做。
