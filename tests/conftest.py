import os
import sys

import pytest

# 没 pip install 也能直接在仓库根目录跑 pytest
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# 下面这些"逐字节一样"的检查，是用整理前的原脚本在这个 RDKit 版本上跑出来的。
# 换了 RDKit 版本，规范 SMILES 的写法可能会变，所以别的版本上跳过这几个检查（数目检查照跑）。
BASELINE_RDKIT = "2026.09.3"


def same_rdkit():
    import rdkit
    return rdkit.__version__ == BASELINE_RDKIT


needs_baseline_rdkit = pytest.mark.skipif(
    not same_rdkit(), reason=f"逐字节对照只在 RDKit {BASELINE_RDKIT} 上做")


def sha1(path):
    import hashlib
    return hashlib.sha1(open(path, "rb").read()).hexdigest()


@pytest.fixture(autouse=True)
def fresh_caches():
    """每个测试都像单独跑一次命令那样，从空缓存开始。
    mr_pipeline 的湾区位点缓存会受同一进程里先算过的分子影响（对称等价位点的编号可能对调），
    化学上等价，但 per_mol 随机抽样抽到的会不同。"""
    from mr_gen.pipeline import mr_pipeline as mp
    mp._bay_cache.clear()
    yield
