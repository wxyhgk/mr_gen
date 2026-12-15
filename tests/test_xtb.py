"""xtb 相关：解析函数不需要 xtb；真跑 xtb 的测试在没装 xtb 时跳过。"""
import shutil

import pytest

from mr_gen.common import total_energy
from mr_gen.coregen import xtb_screen

STDA = """ blah
 excitation energies, transition moments and TDA amplitudes
 state    eV      nm       fL        Rv(corr)
    1    3.218   385.3     0.4210   0.0  -0.95(  80->  81)  0.12(  79->  81)
    2    3.500   354.2     0.0100   0.0   0.70(  79->  81)
"""


def test_parsers(tmp_path):
    p = tmp_path / "x.out"
    p.write_text("  | TOTAL ENERGY             -50.123456789 Eh   |\n junk\n  | TOTAL ENERGY  -50.2 Eh |\n")
    assert total_energy(p) == -50.2
    s = tmp_path / "stda.out"
    s.write_text(STDA)
    r = xtb_screen.parse_stda(s, 3)
    assert r[0]["e"] == 3.218 and r[0]["f"] == 0.421 and r[0]["amp"] == -0.95 and r[0]["trans"] == "80->81"
    assert len(r) == 2


@pytest.mark.skipif(not (shutil.which("xtb") and shutil.which("stda") and shutil.which("xtb4stda")),
                    reason="没装 xtb / sTDA（scripts/install_tools.sh）")
def test_xtb_screen_dobna(tmp_path):
    r = xtb_screen.one(("DOBNA", "c1ccc2c(c1)Oc1cccc3c1B2c1ccccc1O3", str(tmp_path), "", False))
    assert r["status"] == "ok" and r["f1"] > 0.1


@pytest.mark.skipif(not (shutil.which("xtb") and shutil.which("stda") and shutil.which("xtb4stda")),
                    reason="没装 xtb / sTDA（scripts/install_tools.sh）")
def test_xtb_screen_hess_boh_dobna(tmp_path):
    r = xtb_screen.one(("DOBNA", "c1ccc2c(c1)Oc1cccc3c1B2c1ccccc1O3", str(tmp_path), "", True, True, True))
    assert r["status"] == "ok" and r["vib_status"] == "ok"
    assert 20 < r["fwhm"] < 80 and 25 < r["OH_aff"] < 40      # 本机 GFN2：fwhm ≈ 40 meV，OH_aff ≈ 32 kcal/mol
