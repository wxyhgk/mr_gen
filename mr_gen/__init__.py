"""mr_gen：MR-TADF 分子生成工具包。

子模块
  bridge    湾区插桥（bay_bridge）
  pipeline  多条规则串联生成（aza / fuse / bridge / subst）
  fraglib   片段库随机拼接 + 文献稳定性规则
  coregen   六边形格子上枚举 MR 母核 + xtb 初筛、排序、键能
  common    各模块共用的小工具

命令行：mr-gen <命令> ...（或 python -m mr_gen <命令> ...），mr-gen --help 看全部命令。
"""
__version__ = "0.1.0"
