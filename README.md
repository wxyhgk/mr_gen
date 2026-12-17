# mr_gen：MR-TADF 分子生成工具包

把原来 mr-gen 文件夹里分散的四块代码（湾区插桥、规则串联、片段拼接、母核枚举 + xtb 初筛）收成一个 Python 包，
用一个命令 `mr-gen` 调用。各个生成器的规则和结果都没改，只是整理了代码结构。

## 安装

```bash
cd mr_gen
pip install -e .            # 装上以后就有 mr-gen 命令
pip install pytest          # 想跑测试的话
```

需要 Python ≥ 3.9，依赖 rdkit、numpy、networkx、pandas。
xtb 初筛和键能计算还要 xtb 和 sTDA：`bash scripts/install_tools.sh ~/tools && source ~/tools/env.sh`（只有 Linux 版）。

不想装也行：在仓库根目录用 `python -m mr_gen <命令> ...`。

## 在网页上生成（不用装任何东西）

仓库里带了一个 GitHub Actions 工作流 `.github/workflows/generate.yml`：在 GitHub 网页上点按钮、填参数，
GitHub 的服务器就会装好 RDKit、跑 `mr-gen`，跑完把结果做成网页（分子结构图、可搜索、可下载 CSV 和 zip）。

### 第一次：开 GitHub Pages（只做一次）

1. 先按下面「每次生成」跑一次。跑完后仓库里会多一个 `gh-pages` 分支，网页文件都在里面。
2. 打开仓库的 **Settings → Pages**，在 **Build and deployment** 下面：
   **Source** 选 **Deploy from a branch**，**Branch** 选 **gh-pages**，文件夹选 **/ (root)**，点 **Save**。
3. 等一两分钟，网址是 **https://wxyhgk.github.io/mr_gen/** （首页列出历次运行）。

注意：免费账号只有**公开仓库**能开 Pages；公开后网页和结果谁都能看到。仓库设成私有的话，
Pages 用不了，但每次运行的结果仍然能在 Actions 里下载（见下面第 5 步）。

### 每次生成

1. 打开仓库的 **Actions** 标签页（或者在网页首页点「生成新一批」）。
2. 左边选 **生成分子**。
3. 右边点 **Run workflow**，弹出一张表，按需要填（都有默认值，直接跑也行）。
4. 点绿色的 **Run workflow**。几千个分子几分钟跑完；上限 50000 个可能要半小时以上。
5. 跑完以后：
   - 网页：`https://wxyhgk.github.io/mr_gen/runs/<运行编号>/`，首页刷新就能看到新的一行；
   - 或者点进这次运行，最下面 **Artifacts** 里的 `mr_gen-run-<编号>` 是全部输出文件（zip）。

`Run workflow` 按钮只在工作流文件位于仓库**默认分支**上时出现。

### 表里各项

| 项 | 意思 |
|---|---|
| 生成器 | `assemble` 片段拼接（最常用）、`pipeline` 规则串联、`bridge` 湾区插桥 |
| 分子数 | 要多少个不同的分子，只对 assemble 有用，1–50000 |
| 母核 | 逗号隔开。assemble 填片段库里的核名（`mr-gen assemble --list` 第一段）；pipeline / bridge 可以填核名或 SMILES。bridge 留空默认用 azaCzBN（9 号分子） |
| 不要的元素 | 例如 `S,Se`。assemble 在生成时就排除，pipeline / bridge 跑完再删 |
| 步骤 | pipeline 的 `--steps`，写法见上面「规则串联」 |
| 桥 | bridge 的 `--bridges`，例如 `spiroF,CMe2,O` |
| 随机种子 | 换一个数就换一批分子；同样的参数和种子结果一样 |
| 网页上画多少个 | 只影响网页上画图的个数，CSV 里永远是全部 |
| 其他参数 | 原样加在命令后面，例如 `--deut 0.5 --max-mw 1000`（各命令的 `--help` 里有） |

每一页上都写着这次实际跑的命令，想在自己电脑上复现就照抄。
网页由 `scripts/web/run_job.py`（把表里的值变成 mr-gen 命令）和 `scripts/web/build_site.py`（画图、做网页）生成，
本地也能跑：

```bash
GEN=assemble N=200 BAN=S,Se python scripts/web/run_job.py job_out
python scripts/web/build_site.py run job_out site --run-id 1
# 用浏览器打开 site/index.html
```

## 命令一览

```bash
mr-gen --help               # 列出全部命令
mr-gen <命令> --help        # 看某个命令的参数（参数和原来的脚本完全一样）
```

| 命令 | 原来的脚本 | 做什么 |
|---|---|---|
| `bridge` | bridge/bay_bridge.py | 在母核的湾区插桥（C、O、S、N、Si、螺环……） |
| `pipeline` | pipeline/mr_pipeline.py | 多条规则串起来：氮杂 → 并环 → 插桥 → 取代 |
| `assemble` | fraglib/assemble.py | 从片段库随机拼分子，带文献稳定性规则 |
| `coregen` | coregen/coregen.py | 在六边形格子上枚举 MR 母核 |
| `coregen5` | coregen/coregen5.py | 带五元环的 MR 母核 |
| `free-gen` | coregen/ablation/free_gen.py | 消融对照：去掉 MR 规则的母核；可选 C=O 受体、七元环、B–N 键 |
| `xtb-screen` | coregen/xtb_screen.py | xtb 初筛：S0/T1 优化、重组能、sTDA 激发态 |
| `stage2-pick` | coregen/stage2_pick.py（和 run_p9/pick2.py） | 第一轮结果挑进第二轮，加咔唑闭环变体 |
| `rank` | coregen/rank.py | 门槛 + 百分位打分排序 |
| `rank2` | （新）coregen/rank2.py | 只用物理量的新打分：半峰宽、ΔEST、CT 距离、硼的 OH⁻ 亲和能，并和旧分数比 |
| `bde` | coregen/bde.py | 环外杂原子键的键能 |
| `draw` | coregen/draw.py | 画排序结果的结构图 |

## 每一步怎么跑

### 1. 湾区插桥（bridge）

```bash
mr-gen bridge --smiles "c1ccc2c(c1)c1cccc3c1n2-c1cncc2c1B3c1cccc3c4ccccc4n-2c13" --name m9 --out out_m9
mr-gen bridge --list-bridges
```

规则：找两个带 H 的芳香碳，拓扑上隔 4 根键、中间 3 个都是稠合原子、不在同一个环里；
再做一次 3D（ETKDG + MMFF/UFF），两点距离 < 3.8 Å 才算真湾区（真湾区约 3.2–3.5 Å，"Z 字"位点约 4.8 Å 会被筛掉）。
然后在两点之间插一个桥原子，闭成新的六元环。母体和 9 号分子各得 69 个产物，其中 12 个保持对称。

输出：`products.csv`、每个母核的位点图和产物网格图（`--draw-all` 每个产物一张，`--xyz` 写 3D 结构）。

### 2. 规则串联（pipeline）

```bash
mr-gen pipeline --out run1      # 默认两个种子、默认流程
mr-gen pipeline --steps "aza:n=0-1; fuse:n=0-1,rings=benzo/thieno; bridge:n=1-2,bridges=spiroF/O; subst:n=0-2,per_mol=12"
mr-gen pipeline --list          # 桥、取代基、并环的库
```

每一步写成 `名字:键=值,...`，多步用 `;` 隔开。`n` 是这一步做几次，`keep` 是做完按指纹最多留几个，
`per_mol` 是每个输入最多出几个，`sym=1` 只留保持对称的。拥挤规则（离 B、咔唑型 N、桥原子 2 根键以内不挂大基团，
湾区 H 上不挂，两个大基团不互为邻位，两个伸出平面的大基团不挂在相邻芳碳上）写在 `mr_gen/pipeline/mr_pipeline.py` 开头。

输出：`products.csv`、`counts.json`（每一步的数目）、`showcase.png/csv`。

种子也可以直接从排序结果表读（要有 `id`、`smiles` 列，比如 score3 的 `orbital_mr_*.csv`）：
`--seed-csv 表 --seed-gate`（只要 orb_gate=True）`--seed-new`（只要 new_core=True）`--seed-ids G19675,...`。
每个母核单独跑一遍再合并（各母核出的个数一样多）：`scripts/assemble_new/pipeline_per_core.py`。

### 3. 片段拼接（assemble）

```bash
mr-gen assemble --n 3000 --out rand1
mr-gen assemble --n 2000 --weights swap=3,link=1 --deut 0.5 --ban-elements S,Se
mr-gen assemble --list                    # 看片段库
mr-gen assemble --core-csv orbital_mr_run2k.csv --core-gate --core-new --core-only --n 5000
                                          # 用排序表里过门槛的新母核当核
```

片段库是 `mr_gen/fraglib/library.tsv`，照格式加一行就能加片段（`--lib` 可以换成自己的文件）。
稳定性规则（禁用 / 扣分 / 加分 / 只标记）和文献出处见 [`mr_gen/fraglib/STABILITY_RULES.md`](mr_gen/fraglib/STABILITY_RULES.md)，
默认开着，`--no-stability` 关掉，`--min-stab x` 只留分数 ≥ x 的。

并行跑几份再合并：每份换一个 `--seed`，然后 `python3 scripts/fraglib/merge_runs.py OUT N shard1 shard2 ...`。

### 4. 母核枚举 + xtb 初筛（coregen）

```bash
mr-gen coregen --rings 3-8 --out s8.csv
mr-gen coregen5 --rings 4-8 --pent 1-2 --nb 1 --nx 2-4 --out prod.csv
mr-gen xtb-screen prod.csv s1.csv --no-t1 --nproc 4            # 第一轮，不算 T1
mr-gen stage2-pick s1.csv prod.csv s2_in.csv --n 300 --cz-top 80
mr-gen xtb-screen s2_in.csv s2.csv --nproc 4 --keep-xyz xyz     # 第二轮，算 T1 重组能
mr-gen rank s2.csv --known validation/known_out.csv --meta s2_in.csv --outdir out
mr-gen bde out/top.csv bde.csv
mr-gen draw out/top.csv top.png
```

生成规则 R1–R6：

| 规则 | 内容 | 依据 |
|---|---|---|
| R1 交替 | B 放格子的一类顶点，给体（N/O/S）放另一类，HOMO、LUMO 落在错开的两类碳上 | Hatakeyama 2016 Adv. Mater. 28, 2777；Mamada…Hatakeyama 2024 Chem. Soc. Rev. 53, 1624；Pershin 2019 Nat. Commun. 10.1038/s41467-019-08495-5 |
| R2 1,4-BX 环 | 含杂原子的六元环里只有一个 B 加一个对位给体 | 同上；DABNA、DOBNA、ν-DABNA 都是这种环 |
| R3 | 每个 B 至少在两个 1,4-BX 环里 | 已知 MR 母核全满足 |
| R4 | 杂原子互不相连 | 只做 B/N 分开的 MR 类 |
| R5 | 剩下的碳能画出凯库勒式 | 价键要求 |
| R6 | 每个碳都在某个全碳苯环里 | 硼完全嵌在平面骨架里才对空气、水稳定：Zhou…Yamaguchi 2012 JACS |
| 可选 --cz | N-苯基闭环成咔唑 | Xu 2020 Adv. Opt. Mater.；Wang…Duan 2023 Sci. Adv. eadh1434 |
| P1（coregen5） | 每个五元环恰好 1 个给体（休克尔 6π），五元环里不放 B | 硼杂环戊二烯反芳香 |

### 5. 新打分（rank2）：只用物理量

```bash
mr-gen free-gen --all --r1-only --out r1.csv                     # 可选：生成时只加 B/给体交替
mr-gen xtb-screen in.csv out.csv --hess --boh --nproc 4         # 加算半峰宽和硼的 OH⁻ 亲和能
mr-gen rank2 out.csv --outdir out                               # 新旧分数一起排，给出前 50 的 MR 比例
```

新分数 = 发射半峰宽估计（Huang–Rhys）、ΔEST、HOMO/LUMO 质心距离、硼的 OH⁻ 亲和能，四项百分位等权，
不写任何 B/N 结构规则。完全放开生成（不加 B/N 规则）时，前 50 名 MR 从旧分数的 10% 升到 32%，
长程 D–A 从 82% 降到 16%。细节见 docs/coregen_runs.md 最后一节。

### 6. 三条新生成规则（free-gen 选项，默认不开）

```bash
mr-gen free-gen --all --acceptor both --hept 1 --bn --id-prefix G --nproc 4 --out free3_all.csv
```

| 选项 | 放开什么 | 怎么放 |
|---|---|---|
| `--acceptor CO` / `both` | 受体可以是羰基 C=O（DiKTa/QAO 类） | 羰基碳只放六元环的二连顶点，1–2 个；不进五元环，不挨着其它杂原子 |
| `--hept 1` | 一个七元环 | 在只属于一个六元环的边中间插一个顶点；插进去的位置只能放杂原子或受体 |
| `--bn` | B 和 N 直接成键（1,2-氮杂硼杂苯） | 挨着 B 的给体位只能放 N；其它杂原子之间仍不相连 |
| `--phos` | P 当可选给体（三价，和 N 一样） | 三连顶点 N/P，二连顶点 N/O/S/P（二连上的 P 挂苯基）；挨着 B 的位只放 N，不生成 B–P 键 |

不加这些选项时输出和以前逐字节一样。MR 判定和 OH⁻ 亲和能都扩展到了羰基受体；含七元环的分子，
平面门槛改看每个六元环自己的平整度（`rank.plane_ok`）。结果见 docs/coregen_runs.md「规则三轮」。

xtb 门槛、打分、颜色校正、键能的依据，以及 run1 / run_p5 / run_p9 和消融实验的结果，都在
[`docs/coregen_runs.md`](docs/coregen_runs.md)（原来的 coregen/README.md）。

## 目录

```
mr_gen/                 包
  common.py             各模块共用的小工具（见下）
  cli.py                mr-gen 命令入口
  bridge/bay_bridge.py
  pipeline/mr_pipeline.py
  fraglib/              splice.py、assemble.py、stability.py、library.tsv、STABILITY_RULES.md
  coregen/              coregen.py、coregen5.py、free_gen.py、xtb_screen.py、stage2_pick.py、rank.py、bde.py、draw.py
scripts/                不属于包、要的时候手动跑的脚本
  web/                  网页一键生成：run_job.py（表单 → 命令）、build_site.py（结果 → 网页）
  install_tools.sh      装 xtb 和 sTDA
  fraglib/              merge_runs.py（合并并行结果）、draw_sample.py、draw_spiro.py（从结果里挑分子画图）
  ablation/             rank_free.py、plot_free.py（消融实验的统计和画图，要 scipy、matplotlib）
  bridge_explainer/     插桥讲解页：make_data.py 生成 data.json，build.py 拼成 index.html
docs/coregen_runs.md    母核生成的规则依据和运行记录
archive/                一次性脚本和旧结果，只留作记录（见 archive/README.md）
tests/                  pytest
.github/workflows/generate.yml   网页一键生成的工作流
```

`scripts/` 里的脚本要先 `pip install -e .`（它们用 `from mr_gen ... import`）。

### 抽出来的公共函数（mr_gen/common.py）

原来好几个文件各写一份的，现在只留一份：`parse_range`、`strip_h`、`sanitized`、`embed3d`、
`embed_uff`（xtb 起始结构）、`write_xyz`、`rot2d`、`seg_cross`、`maxmin_indices`（指纹挑分散）、`draw_grid`、
`HARTREE`、`xtb_env`、`total_energy`。另外 `rank.gate()` 是门槛，`rank`、`stage2-pick` 共用；
`coregen.add_phenyl()` 是挂苯基，`coregen`、`free-gen` 共用。

## 测试

```bash
pytest -q
```

一共 23 个，二十几秒跑完：插桥的 69/12、母核枚举的数目和找回 DABNA-1/DOBNA/OBN、固定种子的规则串联和片段拼接、
稳定性规则、门槛、命令行。其中 4 个"和整理前逐字节一样"的检查只在 RDKit 2026.09.3 上做，
换了版本规范 SMILES 写法可能变，会自动跳过。要 xtb 的那个测试在没装 xtb 时跳过。

## 和原来比改了什么

- 都放进一个包，用相对 import，去掉了 `sys.path.insert` 和"运行时把 bay_bridge 塞给 mr_pipeline"的写法。
  因此 `pipeline` 的 `--bay-bridge` 参数去掉了（不再需要找那个文件）。
- 每个命令的 `main()` 可以传参数列表，方便在 Python 里直接调用，例如
  `from mr_gen.bridge import bay_bridge; bay_bridge.main(["--smiles", smi, "--out", "x"])`。
- `run_p9/pick2.py` 并进了 `stage2-pick --full-gate`；原文件放在 `archive/`。
- 删掉了没用到的 import 和几个算了没用的变量。生成规则、随机数、输出格式都没动：
  用原脚本和新包跑同样的参数，输出的 CSV 逐字节一样（插桥、规则串联默认流程 18,000 个、片段拼接、
  coregen、coregen5、free-gen、stage2-pick、rank 都对过）。

注意：`pipeline` 的湾区位点有个缓存，同一个 Python 进程里先算过别的分子时，对称等价位点的编号（A1/A2）可能对调。
化学上是一回事，但 `per_mol` 随机抽到的分子会变。单独跑命令没影响；在 Python 里连着调用时，
想要和命令行完全一样的结果，可以先 `mr_pipeline._bay_cache.clear()`。这是原代码就有的行为，没改。
