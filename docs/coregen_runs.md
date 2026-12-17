# coregen：MR 母核自动生成 + xtb 初筛（2026-12-13 的运行记录）

> 整理成 mr_gen 包以后，命令改成了 `mr-gen <命令>`（下面已经换好）。文中提到的 run1/、run_p5/、run_p9/、validation/ 等结果文件夹没有放进代码包，还在原来的 mr-gen 文件夹里。

## 一、生成规则（coregen.py）

在六边形格子上枚举 n 个六元环稠合成的骨架（去掉旋转、镜像重复和带洞的形状），再往顶点上放杂原子。

| 规则 | 内容 | 依据 |
|---|---|---|
| R1 交替 | 六元环格子是二分图（相邻顶点类别相反）。所有 B 放一类顶点，所有给体（N/O/S）放另一类。这样 B 的空 p 轨道吸走和 B 同类碳上的电子（LUMO），N 的孤对推到和 N 同类的碳上（HOMO），两类碳正好错开 | Hatakeyama 2016 Adv. Mater. 28, 2777（DABNA，多重共振）；Mamada…Hatakeyama 2024 Chem. Soc. Rev. 53, 1624（HOMO 在 N 的邻/对位，LUMO 在 B 的邻/对位）；Pershin 2019 Nat. Commun. 10.1038/s41467-019-08495-5（短程电荷转移，交替分布）。本目录 validation/ 的对照实验也支持（见下） |
| R2 1,4-BX 环 | 含杂原子的六元环里只能是一个 B 加一个给体，且处于对位 | 同上；DABNA、DOBNA、ν-DABNA 都是这种环 |
| R3 | 每个 B 至少在两个 1,4-BX 环里 | 已知 MR 母核全满足 |
| R4 | 杂原子互不相连（不出 B–N、N–N 键） | 本代码只做 B/N 分开的 MR 类，B–N 直接相连的 BN-芳烃是另一类 |
| R5 | 剩下的碳必须能画出凯库勒式 | 价键要求 |
| R6 | 每个碳都要落在某个全碳苯环里，不出现 B–CH=CH–X 这种裸露的乙烯片段 | 硼要完全嵌在平面骨架里才对空气、水稳定：Zhou…Yamaguchi 2012 JACS（平面化三芳基硼）。B 只放三连顶点也是为这个 |
| 可选 --cz | N-苯基闭环成咔唑 | 咔唑型 CzBN/BCzBN 峰更窄、红移，且把最弱的环外 C–N 键锁进环里：Xu 2020 Adv. Opt. Mater.；Wang…Duan 2023 Sci. Adv. eadh1434 |

自检：生成器不看任何已知分子，自己找回了 DABNA-1、DOBNA、OBN、ν-DABNA 的骨架。

注意：
- 文献里对"必须对位"并非铁律（Cai…Wang 2026 Chem. Sci. 认为 C–C 连接方式更关键）。所以 `--relax` 可以放开，把间位的也生成出来。
- 两个 B 的母核在 9 个环以下不存在（R1–R6 约束下最小的就是 ν-DABNA 那种 9 环骨架）。

## 二、xtb 初筛（xtb_screen.py → rank.py）

每个分子的计算流程：

1. RDKit 建 3D 结构，GFN2-xTB 优化 S0。
2. GFN2 三重态（--uhf 2）优化 T1，再做两个单点，得到 S0↔T1 总重组能 λ。
3. sTDA-xTB 计算 S1、T1、ΔEST、振子强度 f。

**门槛**（不过就淘汰）：
- f ≥ 0.1
- S1 主要是 HOMO→LUMO（振幅 ≥ 0.8）
- HOMO 和 LUMO 各有 90% 以上在骨架上
- B 保持平面
- HOMO/LUMO 质心距离 ≤ 2.5 Å。MR 是短程电荷转移（Pershin 2019），已知母核在 0.7–2.1 Å
- 骨架偏离平面的均方根 ≤ 0.8 Å。扭曲会展宽光谱、降低稳定性（Sci. Adv. 2023），已知母核最大 0.57 Å

**打分**：λ、ΔEST、HOMO/LUMO 原子重叠三项在池子里的百分位取平均，越小越好。
- λ 越小，峰越窄：Penfold 2022 J. Mater. Chem. C 10.1039/d1tc04748e，重组相关量和 FWHM 相关，R² 约 0.7。
- ΔEST 只用于相对排序。sTDA/TDA 会系统性高估 MR 的 ΔEST：DABNA-1 这里算出 0.56 eV，实验约 0.15–0.18 eV，和 Pershin 2019 的 TD-DFT 结果一样。要准确值得用 SCS-CC2 或双杂化泛函。

**颜色校正**：S1(sTDA) − 0.52 eV。三个参考点：

| 母核 | sTDA S1 (eV) | 校正后 | 文献 |
|---|---|---|---|
| DABNA-1 | 3.218 | 460 nm | 约 460–462 nm |
| ν-DABNA 骨架 | 3.149 | 472 nm | 468–469 nm |
| DOBNA | 3.642 | 397 nm | 396–398 nm |

**稳定性（bde.py，只算前 40 名）**：计算环外 C–N/C–O/C–S 键的中性和阴离子键能。
- 依据：MR 发光体里最弱的是 C–N 键，阴离子态最弱（Sci. Adv. 2023）。
- GFN2 绝对值偏高约 1 eV。DABNA-1 这里算出中性 4.85、阴离子 2.85 eV，文献 DFT 对 t-DABNA 是 3.88 / 1.72 eV。所以只能和 DABNA-1 比相对高低。
- 标 locked 的分子没有环外杂原子键。但环内 C–S 键这里没算：Meng 2023 Nat. Commun. 说 C–S 键在 T1 下会断；Ochi 2025 Mater. Horiz. 又报告 S 类似物的寿命反而更长。这一点要专门算。

## 三、校验（validation/）

- **守规则 vs 违反规则**：250 个守规则的母核，对比 220 个同环数、同组成、但 B/给体处于间位（违反 R1/R2）的对照。

  | 指标 | 分开两组的 AUC |
  |---|---|
  | 能隙 | 0.95 |
  | ΔEST | 0.87 |
  | HOMO/LUMO 重叠 | 0.80 |
  | λ | 0.71 |

  综合分的分布见 validation.png。
- **已知母核的名次**：在这 470 个分子组成的池子里，6 个已知母核排第 1（ν-DABNA）、2（CzBN）、12（DABNA-1）、19（DOBNA）、39（OBN）、87（9 号分子），共 358 个过门槛。
- **已知母核之间的排序**：按 λ 排是 ν-DABNA 39 < CzBN 64 < DOBNA 88 < DABNA-1 100 meV，和实验峰宽顺序一致（ν-DABNA 18 nm 最窄）。

## 四、run1 结果

| 步骤 | 数量 |
|---|---|
| 生成 | 2,166 个（8 环以内全部 1,438；9 环双硼 228；10 环双硼随机抽 500） |
| 第一轮 xtb，不算 T1 | 1,775 个过门槛 |
| 第二轮：前 300 名，加上前 80 名的咔唑闭环变体 | 553 个，补算 λ |
| 加上短程 CT 和平面性门槛后 | 152 个 |

- ν-DABNA 骨架在 152 个里排第 9，DABNA-1 排第 146。
- 文件：
  - ranked.csv：全部排序，附键能
  - top.csv：前 60 名
  - showcase.png：四类各前 4 名
  - top24.png
  - xyz/：GFN2 优化后的 S0 结构

## 五、复现

```bash
bash scripts/install_tools.sh ~/tools && source ~/tools/env.sh
pip install -e .
mr-gen coregen --rings 3-8 --out s8.csv                 # 单硼为主
mr-gen coregen --rings 9 --nb 2 --nx 3-4 --max-heavy 64 --out s9.csv
mr-gen xtb-screen prod.csv s1.csv --no-t1 --nproc 4     # 第一轮
mr-gen stage2-pick s1.csv prod.csv s2_in.csv --n 300 --cz-top 80
mr-gen xtb-screen s2_in.csv s2.csv --nproc 4 --keep-xyz xyz
mr-gen rank s2.csv --known validation/known_out.csv --meta s2_in.csv --outdir out
mr-gen bde some_top.csv bde.csv                         # 需要 T1_ad 列
mr-gen draw out/top.csv top.png
```

4 核机器：第一轮约 50 分钟，第二轮约 25 分钟。

## 没做的

- 查新：PubChem 在这个环境里访问不了，所以没有查哪些已经被报道过。B2O4 双 DOBNA 这类结构很可能已有人做过。
- 合成可行性没有评估。
- 环内 C–S、C–O 键的稳定性没有算。
- ΔEST 的准确值需要用 SCS-CC2 或双杂化泛函复算。

## 消融实验：去掉 MR 规则，只按物理目标排序（ablation/）

目的：看 R1–R3 这些 MR 规则是不是"物理上自己会冒出来"，还是我们把答案塞给了程序。

**生成**（`mr-gen free-gen --all`）：只用通用化学规则——价态、杂原子不相连、凯库勒式、每个碳在某个苯环里；
骨架 4–7 个六元环，其中 0–2 个缩成五元环（每个五元环恰好一个 N/O/S，休克尔芳香），1 个 B，1–3 个给体，B 和给体位置不限。
穷举得全集 18,777 个（`free_all.csv`），其中带五元环的 8,183 个。全集里碰巧满足全部 MR 规则（MR_all）的只有 2.1%。
DABNA-1、DOBNA、OBN 自然在全集里；CzBN（要 9 个环）、ν-DABNA（两个 B）、azaCzBN（吡啶 N）不在。

**抽样**：全集均匀随机 1,500 个（pandas `sample(random_state=1)`），再补进 DABNA-1、DOBNA、OBN 三个（spike=1）→ `sample.csv`。
xtb_screen.py 全套（含 T1）算完 1,502 个，f1 ≥ 0.1 的 1,273 个进排序池。

**排序**（`scripts/ablation/rank_free.py`）：只留 f1 ≥ 0.1；分数 = lam、dEST、olap_HL 三个百分位的平均。
主程序里的 d_HL、plane_rms、core_H/L、S1_amp、B_pyr 门槛全部去掉（它们是看着已知 MR 母核定的）。

**结果**（`archive/ablation_results/summary.txt`、`enrichment.csv`、`enrichment.png`、`top24_free.png`、`mr_found.png`）：
- 前 50 名里 MR_all 12%，随机基线 2.3%，约 5.3 倍（Fisher p = 0.0006）。富集的是"B 有两个对位给体"（R3，3.9 倍）；单看交替（R1）不富集（28% vs 33%）。
- 但前 50 名 88% 不是 MR：大多是 B 挂苯基、HOMO/LUMO 质心相距 4–6 Å 的长程给体–受体分子。
- 单按 lam 排，前 50 名 MR_all 18%；单按 dEST 或 olap_HL 排，前 50 名 MR_all 0%，全是长程电荷转移。
  → 在 xtb 层面，能把 MR 和普通 D–A 分开的是"重组能小（发射窄）"，不是 ΔEST 小。
- 已知母核名次（共 1,273）：DABNA-1 103、DOBNA 131、OBN 246；空间外参照 ν-DABNA 约第 8、CzBN 约第 22。
- 五元环：带五元环的 MR 分子 lam 最低（F11368 72 meV、F11847 83 meV、F12422 85 meV；DABNA-1 100 meV）。
结论：主程序的 R1–R3 和 d_HL ≤ 2.5 Å 门槛不是多余的——它们补上了 xtb 的 ΔEST/重叠管不到的两件事：短程电荷转移（窄发射）和 B 嵌入骨架。

复现：
```
mr-gen free-gen --all --out free_all.csv          # ~7 分钟
# 抽样见 working notes：sample(n=1500, random_state=1) + 3 个已知
mr-gen xtb-screen sample.csv sample_out.csv --workdir wd --nproc 4    # ~50 分钟（4 核）
python3 scripts/ablation/rank_free.py sample_out.csv sample.csv --known validation/known_out.csv --outdir results
python3 scripts/ablation/plot_free.py results/ranked_free.csv --outdir results
```

## 五元环版主生成器（coregen5.py, run_p5/）

规则：在 coregen.py 的 R1–R6 上加 P1——六元环缩成五元环（删掉只属于该环的一个二连顶点），
每个五元环恰好 1 个给体（N/O/S，休克尔 6π，吡咯/呋喃/噻吩型），五元环里不放 B（硼杂环戊二烯反芳香）。
有五元环后图不再是二分图，R1 交替改用最短路奇偶判断（B–给体奇数，给体–给体偶数）。
校验：4–7 环范围内与消融实验里"满足全部 MR 规则且带五元环"的 114 个分子逐个一致。

run_p5：
- prod.csv：4–8 环、1 个五元环、1 个 B、2–4 个给体 → 1,539 个（7 环 114，8 环 1,425），全是第一轮没有的。
- prod_r9.csv：9 环 → 12,234 个（2 个五元环的 1,227 个），其中不含 S 的 3,647 个。还没算 xtb。
- stage1_out.csv：1,539 个不算 T1，1,412 个过门槛。
- stage2_in.csv / stage2_out.csv：总分前 200 + 不含 S 前 100 + 39 个咔唑闭环 = 308 个，含 T1，183 个过全部门槛。
- combined/ranked.csv：和 run1 第二轮合在一起排（335 个过门槛）；combined/ranked_noS_noSe.csv：只过滤掉含 S/Se 的（79 个）。
- top_pent12.png、top_noS12.png、top_pent_noS8.png。
要点：单 B 母核前 20 名里 12 个带五元环，最好的单 B 是 P00440（总第 15，lam 95 meV，ΔEST 0.37，约 478 nm），但几乎都含 S。
不含 S 的五元环母核 102 个里 58 个因 d_HL > 2.5 Å 被淘汰，过门槛的 lam 中位数 144 meV（DABNA-1 100）。

关于 S（用户倾向去掉 S/Se）：Meng 2023 Nat. Commun.（10.1038/s41467-023-39697-7）：C–S 和 C–N 一样会在 T1 断，BDE − E_T1 越小寿命越短；
Ochi 2025 Mater. Horiz.（10.1039/d5mh01353d）：母核 O→S 后 kRISC 约 3 倍、LT50 3.3 倍。两者都成立，S 好不好要看具体 C–S 键在 T1 下的余量。

复现：
```
mr-gen coregen5 --rings 4-8 --pent 1-2 --nb 1 --nx 2-4 --out prod.csv           # ~6 分钟
mr-gen xtb-screen prod.csv stage1_out.csv --workdir wd --nproc 4 --no-t1
mr-gen stage2-pick stage1_out.csv prod.csv all_gated.csv --n 5000 --cz-top 0      # 然后取前 200 + 不含 S 前 100 + 前 40 的咔唑闭环
mr-gen xtb-screen stage2_in.csv stage2_out.csv --workdir wd2 --nproc 4
mr-gen rank run1/stage2_out.csv run_p5/stage2_out.csv --known validation/known_out.csv --meta run1/stage2_in.csv run_p5/stage2_in.csv --outdir run_p5/combined
```

## 9 环、不含 S 的五元环母核（run_p9/）

- 输入：run_p5/prod_r9.csv 里去掉含 S 的 → prod_r9_noS.csv，3,647 个（9 个环，1–2 个五元环）。
- 第一段（不算 T1）：3,644 个算完；3,058 个过 f1/amp/core/B_pyr，1,921 个再过 d_HL ≤ 2.5 和 plane_rms ≤ 0.8。
- 第二段：`stage2-pick --full-gate`（原 pick2.py）按 ΔEST+重叠百分位取前 250 个，再给前 40 个加咔唑闭环变体 210 个，共 460 个补算 T1 重组能；359 个过全部门槛。
- 合并排序：combined/ranked.csv（run1 + run_p5 + run_p9 第二段 + 已知母核，694 个过门槛；加了 src、kind2、n5、hasS 列），
  combined/ranked_noS_noSe.csv（438 个，只过滤）。百分位打分随池子变，和 run_p5/combined 的名次不能直接比。
- 不含 S/Se 前 50：run_p9 31 个、run1 17 个、已知 2 个。最好的单 B 母核 Q10709cz13（B1N3，lam 76 meV，ΔEST 0.35 eV，约 498 nm）排第 2；
  run_p9 的 lam 中位 118 meV，比 7–8 环不含 S 的 144 低。前排多是咔唑/吲哚并咔唑型（和 CzBN 一族相近），新颖性没查。
- 图：top_noS12.png（不含 S/Se 总榜前 12），top_p9_noS12.png（9 环里前 12；图上的 # 是不含 S 榜的名次）。
- 复现：mr-gen xtb-screen prod_r9_noS.csv stage1_out.csv --no-t1；mr-gen stage2-pick s1_out.csv prod_r9_noS.csv stage2_in.csv --n 250 --cz-top 40 --full-gate；
  mr-gen xtb-screen stage2_in.csv stage2_out.csv --keep-xyz xyz；mr-gen rank run1/stage2_out.csv run_p5/stage2_out.csv run_p9/stage2_out.csv --known validation/known_out.csv --outdir run_p9/combined

## 新打分 rank2：只用物理量，能不能把 MR 排到前面（2026-12-15）

结果目录（不在仓库里）：频道文件夹 `mr_gen_runs/score2/`（`results/summary.txt`、`compare_all.csv`、`ranked_*.csv`、`top12_*.png`）。

**新打分**（`mr-gen rank2`，四项百分位等权，项目和权重在跑之前定好，没拿 MR 标签调）：
- `fwhm` 发射半峰宽估计：S0 Hessian + S0 几何上 T1/S0 梯度差（垂直梯度）→ Huang–Rhys 因子 S_k；
  高频模（≥200 cm⁻¹）给泊松振动进程，低频模按室温经典处理 σ_low² ≈ 2kT·λ_low，再加 10 meV 本底高斯，量主峰半高全宽。
  数值例：DABNA-1 λ_low = 7.6 meV → σ_low = √(2×25.85×7.6) ≈ 19.8 meV；√(19.8²+10²) ≈ 22.2 → 2.355×22.2 ≈ 52 meV（程序 53 meV，多出的是高频肩峰）。
  长程 D–A 型（三苯胺苯基接在氧杂硼蒽的 B 上）：λ_low = 42.9 meV → σ_low ≈ 47 meV → 约 113 meV，加肩峰 134 meV。
  只做相对比较：绝对值偏小（DABNA-1 实验约 0.16 eV）。
- `dEST` sTDA-xTB 的 S1−T1。
- `d_HL` HOMO/LUMO 质心距离（连续惩罚，不设门槛）。
- `OH_aff` 硼的 OH⁻ 亲和能（GFN2 + ALPB 水，kcal/mol）：BMes3 18、DABNA-1 20、DOBNA 32、BPh3 38。
  B_sasa（硼露出多少）试过不合适：平面嵌入的 B 露得比 B-苯基还多，但很难锥化，亲和反而小。
- 去掉旧分数里的 olap_HL（和 dEST 一样奖励长程 CT）。

**样本**：free-gen 全集 18,777（4–7 环、0–2 五元环、1 B、1–3 N/O/S）。
三组：free = 随机 600 + 3 个已知；r1 = 生成时要求 B/给体交替（`free-gen --r1-only`）456；
core = 原 coregen + coregen5 规则 394（正好等于全集里 MR_all 的 394 个）。去重 1,230，xtb 全部算完（1 个出错）。
排序池（f1 ≥ 0.1）：free 523、r1 432、core 393。

**完全放开组（free，不加任何 B/N 规则，MR 基线 3.3%，池里 MR 共 17 个）**：

| 排法 | 前 50 MR | 前 50 长程 CT (d_HL>2.5 Å) | 前 5%（26 个）MR | DABNA-1 / DOBNA / OBN 名次 |
|---|---|---|---|---|
| 旧分数 lam+dEST+olap | 10% | 82% | 12% | 50 / 59 / 122 |
| 只按 lam | 22% | 20% | 27% | 7 / 4 / 17 |
| 新分数 | **32%** | **16%** | **58%** | 9 / 8 / 13 |
| 新分数去掉 OH_aff | 26% | 14% | 35% | 39 / 8 / 52 |
| 新分数去掉 d_HL | 28% | 66% | 42% | 13 / 19 / 24 |

旧分数这次复现了消融结论（原来 1,273 个池子前 50：MR 12%、长程 CT 88%）。
新分数前 50 里装下了池里 17 个 MR 中的 16 个（Fisher 单侧 p ≈ 7×10⁻¹⁷）。
前 50 里非 MR 的 34 个中，一部分是 DABNA/OBN 骨架再并一个咔唑或苯并呋喃，五元环上的给体让 R1 奇偶判定不成立，
化学上仍是 MR 型（如 F16614、F12437），所以 32% 是保守数。

**r1 组（生成时加 B/N 交替，MR 基线 8.6%）**：旧分数前 50 MR 38%、CT 46%；新分数 54%、CT 10%，前 5% 77%；已知 10 / 9 / 16。
**core 组（原规则，全是 MR）**：新分数前 50 长程 CT 0%（旧 16%）；已知 47 / 72 / 102（旧 134 / 155 / 214，共 393）。

复现：
```bash
mr-gen free-gen --all --out free_all.csv
mr-gen coregen --rings 4-7 --nb 1 --nx 1-3 --donors N,O,S --out core_hex.csv
mr-gen coregen5 --rings 4-7 --pent 1-2 --nb 1 --nx 1-3 --donors N,O,S --out core_p5.csv
# 抽样写 all_in.csv（id,smiles）和 pools.csv（id,pool）后：
mr-gen xtb-screen all_in.csv all_out.csv --hess --boh --nproc 4       # 4 核约 4.5 小时
python3 scripts/score2/compare_pools.py all_out.csv pools.csv --outdir results
```

## 规则三轮：C=O 受体、七元环、B–N 键（2026-12-15）

结果目录（不在仓库里）：频道文件夹 `mr_gen_runs/rules3/`（`results/summary.txt`、`compare.csv`、`ranked_free3.csv`、
`extra_ranks.csv`、`top12_free3.png`、`mr_in_pool.png`；全集 `free3_all.csv`）。

**三条规则**（`free-gen` 选项，默认不开，不开时输出逐字节不变）：
- `--acceptor both`：受体是 1 个 B，或 1–2 个羰基 C=O（DiKTa/QAO 类）。羰基碳只放六元环的二连顶点（环外双键连 O），
  不进五元环，不挨着别的杂原子位（没有酰胺、1,2-二酮）。同一分子不混用 B 和 C=O。
- `--hept 1`：最多一个七元环。在只属于一个六元环的边中间插一个顶点（和五元环的"缩环"对称）。
  插进去的顶点不在任何苯环里，按 G5 只能放杂原子/受体。不要求休克尔：七元环能折成船式避开反芳香性
  （二苯并氮杂䓬、硼杂䓬都是稳定化合物）。不加螺旋烯。
- `--bn`：B 和给体位可以相邻，那个位只能放 N（1,2-氮杂硼杂苯）；其它杂原子之间仍不相连。

**MR 判定扩展到 C=O**（`rank2.mr_labels`、`free_gen.labels_multi`，两者逐个对过）：受体 = B，没有 B 时是环上的羰基碳。
R1 受体–给体奇数步、给体之间和受体之间偶数步；R2 含杂原子的六元环恰好一个受体 + 一个对位给体；
R3 有原子同时在两个以上 1,4-受体/给体环里（B 型 = B 有两个对位给体，和以前一样；DiKTa 型 = N 有两个对位羰基）。
吖啶酮、氧杂蒽酮这类只有一对对位的不算 MR。含 B–N 键的六元环不满足 R2，所以 B–N 分子都不算 MR。
`OH_aff` 对羰基受体算 OH⁻ 加到羰基碳上的亲和能。

**七元环的平面门槛**（`rank.plane_ok`，只在 `rank` / `stage2-pick --full-gate` 里用，rank2 本来就没有平面门槛）：
七元环分子整体 plane_rms 中位数 0.65–0.76 Å（不含七元环的 0.10–0.26），改看每个六元环自己的平整度 plane_rms_hex ≤ 0.30 Å
（不含七元环、已过 0.8 门槛的 327 个分子的 99% 分位 0.32）。七元环分子 98.6% 能过；它们不平的代价体现在半峰宽上：
fwhm 中位数 B 型 118 meV、C=O 型 173 meV（不含七元环的 76、73）。

**全集**：117,489（老全集 18,777 全在里面）。B 型 76,150、C=O 型 41,339；含七元环 56,622；含 B–N 键 45,545。
MR：B 型 394（和以前一样），C=O 型 44。**DiKTa 自己生成出来了**（G00080，5 环、2 个 C=O、1 个三连 N）。

**排序池**：随机 600（种子 1）+ 4 个文献分子（DABNA-1、DOBNA、OBN、DiKTa），xtb 全部算完；进排序池（f1 ≥ 0.1）448。
池里 MR 只有 6 个（1.3%；score2 基线 17 个，3.3%）：空间变大 6 倍，MR 没怎么增加，随机样本里 MR 被稀释。

| | score2 基线（free 组） | 规则三轮 |
|---|---|---|
| 排序池 / 池里 MR | 523 / 17（3.3%） | 448 / 6（1.3%） |
| 前 50 MR | 32% | 8% |
| 池里 MR 进前 50 | 16 / 17 | 4 / 6 |
| 前 50 长程 D–A | 16% | 12% |
| DABNA-1 / DOBNA / OBN | 9 / 8 / 13 | 2 / 24 / 16 |
| DiKTa | — | 63 |

前 50 里 C=O 型 29 个（都不是 MR：吖啶酮、氧杂蒽酮、硫杂蒽酮式的单对对位，半峰宽估计 24–31 meV，比 DABNA-1 还窄）、
七元环 3 个、B–N 13 个。前 50 被这类刚性单羰基分子占了一半，是前 50 MR 比例掉下来的主因之一。
两个可能偏向羰基的地方：OH_aff 羰基中位数 26、硼 36 kcal/mol（去掉 OH_aff 后 DOBNA 升到第 2，前 50 MR 10%）；
羰基化合物的 T1 可能是 n→π*，半峰宽用 T1 梯度近似 S1，对它们不一定准。没做 DFT。
另把 43 个没抽中的 C=O 型 MR 一个个放进池里：名次中位数 97 / 449，7 个进前 50。

复现：
```bash
mr-gen free-gen --all --acceptor both --hept 1 --bn --id-prefix G --nproc 4 --out free3_all.csv   # 4 核约 25 分钟
python3 scripts/rules3/make_pool.py free3_all.csv ../score2/all_out.csv --n 600 --seed 1        # 能复用 score2 的就复用
mr-gen xtb-screen xtb_in.csv xtb_out.csv --hess --boh --nproc 4                                  # 634 个，4 核约 2 小时
python3 scripts/rules3/compare.py xtb_out.csv reuse_out.csv --meta free3_all.csv --pool pool_in.csv \
    --extra co_mr_in.csv --baseline ../score2/results/compare_all.csv --outdir results
```

## 只保留 B 受体（七元环 + B–N 键，不加 C=O）

用户决定先做完 B/N 部分，C=O 先放一放。全集取规则三轮全集里受体是 B 的 76,150 个（等同 `--acceptor B --hept 1 --bn`），
同样随机 600（种子 1）+ DABNA-1/DOBNA/OBN，xtb 全算完，进排序池 391。结果在 `mr_gen_runs/rulesB/`。

| score2 新分数 | 基线（free 组） | 只保留 B |
|---|---|---|
| 前 50 MR | 32% | 14% |
| 池里 MR 进前 50 | 16/17 | 7/8 |
| 前 50 长程 D–A | 16% | 8% |
| 前 5% MR | 58% | 30% |
| DABNA-1 / DOBNA / OBN | 9 / 8 / 13 | 5 / 6 / 9（共 391） |

前 50 里含 B–N 键 33 个、七元环 3 个。按现在的 MR 判定，B–N 键和七元环分子都不算 MR（B–N 环过不了 R2），
所以前 50 MR 比例被这 33 个 B–N 分子压低；它们多是 B 上带苯基的 1,2-氮硼杂芳烃，d_HL 中位 1.25 Å，长程 D–A 只有 4 个。

```bash
python3 -c "import pandas as pd; d=pd.read_csv('../rules3/free3_all.csv'); d[d.acc=='B'].to_csv('freeB_all.csv', index=False)"
python3 scripts/rules3/make_pool.py freeB_all.csv old_out.csv --n 600 --seed 1   # old_out = rules3 + score2 的 xtb 结果
mr-gen xtb-screen todo_in.csv xtb_out.csv --hess --boh --nproc 4                  # 588 个，4 核约 2 小时
python3 scripts/rules3/compare.py xtb_out.csv reuse_out.csv --meta freeB_all.csv --pool pool_in.csv \
    --baseline ../score2/results/compare_all.csv --outdir results
```

### 轨道检查：前 50 里的 B–N 分子是不是 MR 型

`scripts/rulesB/orbital_mr.py` 用同一构象种子重做 S0 优化拿轨道（几何和原结果完全一致），算两个数：
交替度 A（骨架相邻原子上 HOMO−LUMO 权重差符号相反的程度，−1..1）和分离度 S（½Σ|wH−wL|，0..1）。
判据 A ≥ 0.7 且 S ≥ 0.6：结构判定的 8 个 MR 过 7 个，35 个长程 D–A 过 0 个，前 50 里 33 个 B–N 分子过 0 个
（A 中位 0.22，S 中位 0.50：HOMO、LUMO 铺在同一片 π 体系上）。所以前 50 的 MR 比例还是 12–14%；
B–N 分子的 fwhm、dEST 和 MR 差不多，score2 分不开它们。七元环 G104538 fwhm 498 meV 仍排 31：四项等权平均没有单项下限。

### score3：新分数 + 轨道门槛

门槛：A_alt ≥ 0.7、S_sep ≥ 0.6（xtb_screen.orbital_alternation，新跑的 xtb-screen 直接输出这两列）且 fwhm ≤ 150 meV；
过门槛的排前面，门槛内按新分数。数值看只保留 B 一轮的对照定（结构 MR A 0.77–0.98，长程 D–A 中位 −0.43，B–N 普通 π–π* 的 S 中位 0.50；
所有结构 MR 的 fwhm ≤ 94 meV）。xtb 不用重算，只重做一次 S0 优化拿轨道（`scripts/rulesB/orbital_mr.py`，几何和原结果完全一致）。
重排用 `scripts/rulesB/compare3.py`，结果在 `mr_gen_runs/rulesB/results/summary_score3.txt`。

| | score2 free 组 score2 | 同池 score3 | 只保留 B score2 | 同池 score3 |
|---|---|---|---|---|
| 过门槛 / 其中结构 MR | — | 51 / 10 | — | 13 / 7 |
| 前 50 MR | 32% | 20% | 14% | 16%（池里只有 8 个 MR，16% 是上限） |
| 前 50 长程 D–A | 16% | 2% | 8% | 6% |
| DABNA-1 / DOBNA / OBN | 9 / 8 / 13 | 6 / 5 / 8 | 5 / 6 / 9 | 2 / 3 / 6 |

轨道判定和结构判定对不上：free 组里 41 个结构上不算 MR 的过了门槛（多是咔唑并入的 DABNA 型、B 上带苯基的单臂 B–S/B–N，
R3 不满足），7 个结构 MR 没过（轨道铺到并上去的萘、菲上，d_HL 1.7–3.1 Å）。前 50 MR 比例的升降取决于信哪一种判定。

**MR 以轨道判定为准**（用户 2026-12-17 定）：rank2 输出 MR_orb（A_alt ≥ 0.7 且 S_sep ≥ 0.6），stats 多出 MRorb_top50 等列；结构判定 MR_all 留着对照。
按轨道判定，前 50 MR：只保留 B 池 score2 12% → score3 26%（池里轨道 MR 17 个，其中 4 个 fwhm 超上限）；
score2 free 组 score2 34% → score3 100%（池里轨道 MR 52 个；score3 的门槛就是这个判据加 fwhm 上限，所以 100% 是按定义来的，
真正要看的是 score2 只有 34%，以及门槛内的排序）。

## P 当可选给体（只数空间，没算 xtb）

`mr-gen free-gen --all --hept 1 --bn --phos --id-prefix P --nproc 2 --out freeP_all.csv`（`mr_gen_runs/phos/`）。
P 三价，放法和 N 一样：三连顶点 N/P，二连顶点 N/O/S/P（二连上的 P 挂苯基），五元环里的 P 算一个给体（磷杂环戊二烯）；
杂原子之间仍不相连，`--bn` 时挨着 B 的位只放 N（不生成 B–P 键）。

| 六元环数 | 只用 B（现在） | 加 P 全集 | 其中含 P |
|---|---|---|---|
| 4 | 51 | 63 | 12 |
| 5 | 706 | 1,118 | 412 |
| 6 | 7,744 | 13,156 | 5,412 |
| 7 | 67,649 | 119,750 | 52,101 |
| 合计 | 76,150 | 134,087 | 57,937 |

原来的 76,150 个全在里面；含 P 的里 1 个 P 47,950、2 个 9,429、3 个 558；P 在五元环里的 24,608。结构判定的 MR 394 → 786（含 P 的 392）。

## 只用 B 受体，2,000 个，score3（2026-12-17，`mr_gen_runs/run2k/`）

池：上一轮只用 B 的 603 个全留 + 从其余 B 受体分子里随机抽 1,397 个（seed 2）= 2,000；按规范 SMILES 复用旧结果 631 个，新算 xtb 1,369 个（全部 ok）。
f1≥0.1、振动正常的 1,373 个进排序。母核比较：`scripts/b2k/new_cores.py`（母核 = 骨架原子的片段 SMILES，和 score2 基线池、只用 B 那一轮的轨道 MR 比）。

| | score2 | score3 |
|---|---|---|
| 过门槛（A≥0.7、S≥0.6、fwhm≤150） | — | 47（结构 MR 11） |
| 前 50 轨道 MR | 24% | 94% |
| 前 50 结构 MR | 22% | 22% |
| 前 50 长程 D–A | 6% | 10% |
| DABNA-1 / DOBNA / OBN | 14 / 27 / 26 | 4 / 8 / 7 |

池里轨道 MR 52 个，母核 52 种，以前几轮没出现的 35 种（过门槛 34）。结构 MR 18 个，7 个没过门槛（A 0.01–0.62）。门槛内含 B–N 键 3 个、七元环 13 个。

## 含 P 的 500 个，score3（2026-12-17，`mr_gen_runs/runP/`）

从 `--phos` 空间含 P 的 57,937 个里随机抽 500 个（seed 3；1 个 P 413、2 个 83、3 个 4），xtb 全部 ok，f1≥0.1 的 380 个进排序。
再和上面 2,000 个只用 B 的合成一个池子（1,753 个）一起排，看 P 排在哪：`scripts/phos/p_compare.py`。

| | 含 P | 只用 B |
|---|---|---|
| 进排序 | 380 | 1,373 |
| 过门槛 | 12（3.2%） | 47（3.4%） |
| 合池最好名次 | #14 | #1 |
| 合池前 50 | 8 | 42 |
| 门槛内 fwhm 中位数（meV） | 91 | 89 |
| 门槛内 ΔEST 中位数（eV） | 0.53 | 0.55 |
| 门槛内重组能 λ 中位数（meV） | 228 | 172 |

P 不在结构 MR 标签里（结构 MR 0），所以只看轨道判定。合池里已知分子 DABNA-1/DOBNA/OBN 4/7/8。

## 新母核拼接组装（2026-12-17，`mr_gen_runs/assemble_new/`）

把 2,000 个那轮里 34 个过门槛的新母核当核/种子，两种拼法各跑一轮：`scripts/assemble_new/`（见该目录和结果目录的 README）。
34 个里 30 个含 S，不含 S 的只有 G19675、G116615、G113873、G87316。

| | 串联 pipeline（每核 300） | 片段库 assemble（每核 150） |
|---|---|---|
| 个数 | 10,200 | 5,100 |
| 被禁用规则扔掉 / 标出 | 1 | 735（生成时扔掉：氧膦 487、吖啶 C–N 248） |
| 一分不扣（stab_score ≥ 0） | 7,050 | 2,167 |
| 带螺 | 3,856 | 949 |
| 成品不含 S | 853 | 908 |
| 只看 4 个不含 S 的母核 | 1,200（不扣分 427，带螺 516） | 583（不扣分 155，带螺 125） |

用时：串联 6.8 min（3 进程），片段库约 6 min（4 分片）。片段库的 swap 会换掉母核上的给体原子（1,896 个），
这样的分子母核已不是过门槛的那个。S 母核的 stab_score 有 core_S 的 +0.5 文献加分，所以"一分不扣"偏多。完整分子没跑 xtb。
