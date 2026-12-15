# archive：一次性脚本和旧结果，只留作记录

这里的东西不属于包，也不会被 import。

| 文件 | 原来的位置 | 说明 |
|---|---|---|
| run_p9/pick2.py | coregen/run_p9/pick2.py | run_p9 第二段挑分子用的一次性脚本，路径写死。原样保留。现在用 `mr-gen stage2-pick s1_out.csv prod_r9_noS.csv stage2_in.csv --n 250 --cz-top 40 --full-gate` 能得到同样的 stage2_in.csv（测试里核对过）。 |
| ablation_results/summary.txt | coregen/ablation/results/summary.txt | 消融实验的统计结果（scripts/ablation/rank_free.py 的输出），docs/coregen_runs.md 里引用的数字出自这里。 |
