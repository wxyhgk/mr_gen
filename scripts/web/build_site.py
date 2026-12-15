"""把一次运行的结果做成静态网页，加进网站目录（GitHub Pages 的 gh-pages 分支）。

  site/index.html                 首页：历次运行列表 + "生成新一批"按钮
  site/runs/<编号>/index.html     这次运行：参数、下载链接、分子网格（可翻页、可搜索）
  site/runs/<编号>/molecules.csv  全部分子
  site/runs/<编号>/results.zip    整个输出文件夹（CSV、展示图、统计……）
  site/runs/<编号>/svg/*.svg      前 SHOW 个分子的结构图

用法: python scripts/web/build_site.py run OUTDIR SITEDIR --run-id 12 [--show 300]   # 做这次运行的页面 + 首页
      python scripts/web/build_site.py index SITEDIR                                # 只按 runs/*/meta.json 重建首页
运行参数从环境变量读（GEN、N、CORES、BAN、STEPS、BRIDGES、SEED、EXTRA），
GITHUB_REPOSITORY / GITHUB_SERVER_URL / GITHUB_RUN_ID 用来拼链接，本地跑时可以没有。
"""
import argparse
import csv
import datetime as dt
import html
import json
import os
import shutil
import zipfile

PARAMS = [("GEN", "生成器"), ("N", "分子数"), ("CORES", "母核"), ("BAN", "不要的元素"),
          ("STEPS", "步骤"), ("BRIDGES", "桥"), ("SEED", "随机种子"), ("EXTRA", "其他参数")]

LABEL = dict(PARAMS)

CSS = """
:root{--bg:#fafaf9;--fg:#1c1917;--muted:#78716c;--card:#fff;--line:#e7e5e4;--accent:#2563eb}
@media (prefers-color-scheme:dark){:root{--bg:#1c1917;--fg:#f5f5f4;--muted:#a8a29e;--card:#292524;--line:#44403c;--accent:#60a5fa}
 .mol img{filter:invert(1) hue-rotate(180deg)}}
*{box-sizing:border-box}body{margin:0;font:15px/1.6 system-ui,-apple-system,"PingFang SC","Microsoft YaHei",sans-serif;background:var(--bg);color:var(--fg)}
main{max-width:1200px;margin:0 auto;padding:24px 16px 64px}
h1{font-size:24px;margin:0 0 4px}h2{font-size:18px;margin:28px 0 8px}
a{color:var(--accent)}.muted{color:var(--muted)}
.btn{display:inline-block;padding:8px 14px;border-radius:8px;background:var(--accent);color:#fff;text-decoration:none;font-weight:600;margin:4px 8px 4px 0}
.btn.alt{background:transparent;color:var(--accent);border:1px solid var(--accent)}
table{border-collapse:collapse;width:100%;background:var(--card)}td,th{border-bottom:1px solid var(--line);padding:6px 10px;text-align:left;vertical-align:top}
code{font-size:13px;word-break:break-all}
.grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(240px,1fr));gap:12px;margin-top:12px}
.mol{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:8px;font-size:12px}
.mol img{width:100%;height:190px;object-fit:contain;background:#fff;border-radius:6px}
.mol .id{font-weight:600;font-size:13px}.mol .smi{color:var(--muted);word-break:break-all;max-height:3.2em;overflow:hidden;cursor:pointer}
.bar{display:flex;gap:8px;align-items:center;flex-wrap:wrap;margin-top:12px}
input{padding:6px 10px;border:1px solid var(--line);border-radius:8px;background:var(--card);color:var(--fg);min-width:240px}
button{padding:6px 12px;border:1px solid var(--line);border-radius:8px;background:var(--card);color:var(--fg);cursor:pointer}
"""

RUN_JS = """
const rows = JSON.parse(document.getElementById('data').textContent);
const PER = 48; let page = 0, list = rows;
const grid = document.getElementById('grid'), info = document.getElementById('info');
function esc(s){return String(s).replace(/[&<>"]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[c]))}
function draw(){
  const pages = Math.max(1, Math.ceil(list.length / PER)); page = Math.min(page, pages - 1);
  grid.innerHTML = list.slice(page*PER, page*PER+PER).map(r =>
    `<div class="mol"><img loading="lazy" src="svg/${r.i}.svg" alt="${esc(r.id)}">
     <div class="id">${esc(r.id)}</div><div>${esc(r.extra)}</div>
     <div class="smi" title="点一下复制 SMILES" data-s="${esc(r.smiles)}">${esc(r.smiles)}</div></div>`).join('');
  info.textContent = `第 ${page+1} / ${pages} 页，共 ${list.length} 个`;
}
grid.addEventListener('click', e => { const s = e.target.closest('.smi'); if (!s) return;
  navigator.clipboard.writeText(s.dataset.s).then(() => { const t = s.textContent; s.textContent = '已复制'; setTimeout(() => s.textContent = t, 800); }); });
document.getElementById('prev').onclick = () => { if (page > 0) { page--; draw(); } };
document.getElementById('next').onclick = () => { page++; draw(); };
document.getElementById('q').oninput = e => { const q = e.target.value.trim().toLowerCase(); page = 0;
  list = q ? rows.filter(r => (r.id + ' ' + r.smiles + ' ' + r.extra).toLowerCase().includes(q)) : rows; draw(); };
draw();
"""


def page(title, body, script=""):
    return (f'<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">'
            f'<meta name="viewport" content="width=device-width,initial-scale=1">'
            f'<title>{html.escape(title)}</title><style>{CSS}</style></head>'
            f'<body><main>{body}</main>{script}</body></html>')


def find_csv(out):
    for name in ("molecules.csv", "products.csv"):
        p = os.path.join(out, name)
        if os.path.exists(p):
            return p
    raise SystemExit(f"{out} 里没有 molecules.csv 或 products.csv")


def mol_svg(smiles):
    from rdkit import Chem                       # 只有画图要 RDKit；只重建首页时不用装
    from rdkit.Chem import rdDepictor
    from rdkit.Chem.Draw import rdMolDraw2D
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return None
    rdDepictor.SetPreferCoordGen(True)
    rdDepictor.Compute2DCoords(m)
    d = rdMolDraw2D.MolDraw2DSVG(320, 240)
    d.drawOptions().clearBackground = True
    d.drawOptions().addStereoAnnotation = False
    rdMolDraw2D.PrepareAndDrawMolecule(d, m)
    d.FinishDrawing()
    return d.GetDrawingText()


def links():
    repo = os.environ.get("GITHUB_REPOSITORY", "")
    server = os.environ.get("GITHUB_SERVER_URL", "https://github.com")
    if not repo:
        return None, None
    wf = f"{server}/{repo}/actions/workflows/generate.yml"
    run = os.environ.get("GITHUB_RUN_ID")
    return wf, (f"{server}/{repo}/actions/runs/{run}" if run else None)


def build_run(out, site, run_id, show):
    rdir = os.path.join(site, "runs", str(run_id))
    if os.path.exists(rdir):
        shutil.rmtree(rdir)
    os.makedirs(os.path.join(rdir, "svg"))

    src = find_csv(out)
    shutil.copy(src, os.path.join(rdir, "molecules.csv"))
    with zipfile.ZipFile(os.path.join(rdir, "results.zip"), "w", zipfile.ZIP_DEFLATED) as z:
        for root, _, files in os.walk(out):
            for fn in files:
                p = os.path.join(root, fn)
                z.write(p, os.path.relpath(p, out))

    with open(src, newline="") as f:
        rows = list(csv.DictReader(f))
    data = []
    for r in rows:
        if len(data) >= show:
            break
        svg = mol_svg(r.get("smiles", ""))
        if svg is None:
            continue
        i = f"{len(data) + 1:05d}"
        with open(os.path.join(rdir, "svg", f"{i}.svg"), "w") as f:
            f.write(svg)
        extra = "  ".join(r[k] for k in ("formula", "mw") if r.get(k))
        more = next((r[k] for k in ("recipe", "rules", "bridges") if r.get(k)), "")
        data.append({"i": i, "id": r.get("id") or i, "smiles": r["smiles"],
                     "extra": (extra + ("  ·  " + more if more else "")).strip()})

    params = {k: os.environ.get(k, "").strip() for k, _ in PARAMS}
    cmd = ""
    if os.path.exists(os.path.join(out, "command.txt")):
        cmd = open(os.path.join(out, "command.txt")).read().strip()
    meta = {"run_id": run_id, "time": dt.datetime.now(dt.timezone(dt.timedelta(hours=8))).strftime("%Y-%m-%d %H:%M"),
            "n_total": len(rows), "n_shown": len(data), "params": params, "command": cmd}
    wf, run_url = links()
    meta["run_url"] = run_url
    with open(os.path.join(rdir, "meta.json"), "w") as f:
        json.dump(meta, f, ensure_ascii=False, indent=1)

    ptab = "".join(f"<tr><th>{lab}</th><td><code>{html.escape(params[k])}</code></td></tr>"
                   for k, lab in PARAMS if params[k])
    shown = (f"下面画了前 {len(data)} 个，全部 {len(rows)} 个在 CSV 里。" if len(data) < len(rows)
             else f"共 {len(rows)} 个，全部画在下面。")
    body = (f'<p><a href="../../">← 所有运行</a></p><h1>第 {run_id} 次运行</h1>'
            f'<p class="muted">{meta["time"]}（北京时间） · {len(rows)} 个分子</p>'
            f'<p><a class="btn" href="molecules.csv" download>下载 CSV</a>'
            f'<a class="btn alt" href="results.zip" download>下载全部结果 (zip)</a>'
            + (f'<a class="btn alt" href="{html.escape(run_url)}">运行日志</a>' if run_url else "") + "</p>"
            f'<h2>参数</h2><table>{ptab}</table>'
            + (f'<p class="muted">实际命令：<code>{html.escape(cmd)}</code></p>' if cmd else "")
            + f'<h2>分子</h2><p class="muted">{shown}点 SMILES 可以复制。</p>'
            '<div class="bar"><input id="q" placeholder="搜索 编号 / SMILES / 分子式 / 规则">'
            '<button id="prev">上一页</button><button id="next">下一页</button><span id="info" class="muted"></span></div>'
            '<div id="grid" class="grid"></div>'
            '<script type="application/json" id="data">'
            + json.dumps(data, ensure_ascii=False).replace("</", "<\\/") + "</script>")
    with open(os.path.join(rdir, "index.html"), "w") as f:
        f.write(page(f"mr_gen 第 {run_id} 次运行", body, f"<script>{RUN_JS}</script>"))
    return meta


def build_index(site):
    runs = []
    rroot = os.path.join(site, "runs")
    for d in os.listdir(rroot) if os.path.isdir(rroot) else []:
        p = os.path.join(rroot, d, "meta.json")
        if os.path.exists(p):
            runs.append(json.load(open(p)))
    runs.sort(key=lambda m: int(m["run_id"]) if str(m["run_id"]).isdigit() else 0, reverse=True)
    wf, _ = links()
    rows = "".join(
        f'<tr><td><a href="runs/{m["run_id"]}/">#{m["run_id"]}</a></td><td>{m["time"]}</td>'
        f'<td>{html.escape(m["params"].get("GEN", ""))}</td><td>{m["n_total"]}</td>'
        f'<td>{html.escape("；".join(f"{LABEL.get(k, k)} {v}" for k, v in m["params"].items() if v and k != "GEN"))}</td>'
        f'<td><a href="runs/{m["run_id"]}/molecules.csv" download>CSV</a></td></tr>' for m in runs)
    body = ('<h1>mr_gen 分子生成</h1><p class="muted">MR-TADF 分子生成器的运行结果。每次运行一页，可以看结构、下载 CSV。</p>'
            + (f'<p><a class="btn" href="{html.escape(wf)}">生成新一批</a> '
               '<span class="muted">打开后点右边的 Run workflow，填好参数再点绿色的 Run workflow。跑完几分钟后刷新这一页。</span></p>'
               if wf else "")
            + '<h2>历次运行</h2><table><tr><th>编号</th><th>时间</th><th>生成器</th><th>分子数</th><th>参数</th><th></th></tr>'
            + (rows or '<tr><td colspan="6" class="muted">还没有运行</td></tr>') + "</table>")
    with open(os.path.join(site, "index.html"), "w") as f:
        f.write(page("mr_gen 分子生成", body))
    open(os.path.join(site, ".nojekyll"), "w").close()


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("out")
    r.add_argument("site")
    r.add_argument("--run-id", required=True)
    r.add_argument("--show", type=int, default=300, help="网页上最多画多少个分子")
    i = sub.add_parser("index")
    i.add_argument("site")
    a = ap.parse_args()
    os.makedirs(a.site, exist_ok=True)
    if a.cmd == "run":
        meta = build_run(a.out, a.site, a.run_id, a.show)
        print(f"网页：{a.site}/runs/{a.run_id}/index.html（{meta['n_shown']} / {meta['n_total']} 个分子画了图）")
    build_index(a.site)


if __name__ == "__main__":
    main()
