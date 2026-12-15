"""统一命令行入口：mr-gen <命令> [参数]。每个命令就是原来那个脚本，参数一样。"""
import importlib
import sys

# 命令名 → (模块, 一句话说明)
COMMANDS = {
    "bridge":      ("mr_gen.bridge.bay_bridge",   "湾区插桥：在母核湾区插 C/O/S/N/Si/螺环桥"),
    "pipeline":    ("mr_gen.pipeline.mr_pipeline", "多条规则串联：aza → fuse → bridge → subst"),
    "assemble":    ("mr_gen.fraglib.assemble",    "从片段库随机拼分子（带文献稳定性规则）"),
    "coregen":     ("mr_gen.coregen.coregen",     "六边形格子上枚举 MR 母核（R1–R6）"),
    "coregen5":    ("mr_gen.coregen.coregen5",    "带五元环的 MR 母核"),
    "free-gen":    ("mr_gen.coregen.free_gen",    "消融对照：去掉 MR 规则的母核生成"),
    "xtb-screen":  ("mr_gen.coregen.xtb_screen",  "xtb 初筛（S0/T1 优化 + sTDA），需要 xtb"),
    "stage2-pick": ("mr_gen.coregen.stage2_pick", "第一轮结果 → 挑进第二轮（加咔唑闭环变体）"),
    "rank":        ("mr_gen.coregen.rank",        "按门槛 + 百分位打分排序"),
    "rank2":       ("mr_gen.coregen.rank2",       "只用物理量的新打分（半峰宽、ΔEST、CT 距离、B 裸露）并和旧分数比"),
    "bde":         ("mr_gen.coregen.bde",         "环外杂原子键的键能（xtb），需要 xtb"),
    "draw":        ("mr_gen.coregen.draw",        "画排序结果的结构图"),
}


def usage():
    lines = ["用法: mr-gen <命令> [参数]    （mr-gen <命令> --help 看该命令的参数）", "", "命令:"]
    lines += [f"  {k:12s} {v[1]}" for k, v in COMMANDS.items()]
    return "\n".join(lines)


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] in ("-h", "--help", "help"):
        print(usage())
        return 0
    cmd, rest = argv[0], argv[1:]
    if cmd not in COMMANDS:
        print(f"未知命令 {cmd}\n\n{usage()}", file=sys.stderr)
        return 2
    sys.argv = [f"mr-gen {cmd}"] + rest       # 让 argparse 的帮助里显示 mr-gen <命令>
    mod = importlib.import_module(COMMANDS[cmd][0])
    return mod.main(rest)
