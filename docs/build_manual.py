"""manual_src.html 의 자리표시자를 채워 단일 파일 manual.html 을 만든다.

먼저 examples/paper_figures.py 를 실행해 그림과 results.json 을 만들어 두어야 한다.
    python docs/build_manual.py
"""
import base64
import html
import json
import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DOCS, OUT = ROOT / "docs", ROOT / "examples" / "output"

src = (DOCS / "manual_src.html").read_text(encoding="utf-8")
res = json.loads((OUT / "results.json").read_text(encoding="utf-8"))

# 순수 vs 보정 표
ref_T = {"1.0": ("A: p_f=1 m", 3.4200), "5.0": ("B: p_f=5 m", 6.0990), "10.0": ("C: p_f=10 m", 8.5000)}
rows = []
for k, (lbl, T) in ref_T.items():
    d = res["pure_vs_refined"][k]
    rows.append(f"<tr><td>{lbl}</td><td class='num'>{T:.3f}</td><td class='num'>{d['pure']:.3f}</td>"
                f"<td class='num'><b>{d['refined']:.3f}</b></td></tr>")
src = src.replace("{{PURE_TABLE}}", "\n".join(rows))

# 일반화 결과 표
rows = []
for g in res["generalized"]:
    meth = "해석적 7구간" if "jerks" in g else "LP 대비해"
    rows.append(f"<tr><td>{g['case']}</td><td>{tuple(g['initial'])}</td><td>{tuple(g['target'])}</td>"
                f"<td>{meth}</td><td class='num'>{g['T']:.6f}</td><td class='num'>{g['error']:.2e}</td></tr>")
src = src.replace("{{GEN_TABLE}}", "\n".join(rows))

# 테스트 출력
env = dict(os.environ, PYTHONIOENCODING="utf-8")
p = subprocess.run([sys.executable, str(ROOT / "tests" / "run_tests.py")], capture_output=True,
                   text=True, encoding="utf-8", env=env)
src = src.replace("{{TEST_OUTPUT}}", html.escape(p.stdout.strip()))

# 수식 \( ... \) → matplotlib mathtext 로 SVG 사전 렌더링 (오프라인에서도 표시)
import io
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["mathtext.fontset"] = "stix"
plt.rcParams["svg.fonttype"] = "path"


def tex_svg(tex: str) -> str:
    t = tex.replace(r"\tfrac", r"\frac").replace(r"\!", "")
    t = re.sub(r"\\le(?![a-zA-Z])", r"\\leq", t)
    t = re.sub(r"\\ge(?![a-zA-Z])", r"\\geq", t)
    t = t.replace(r"\left(", "(").replace(r"\right)", ")").replace("&lt;", "<")
    fig = plt.figure(figsize=(0.01, 0.01))
    fig.text(0, 0, f"${t}$", fontsize=12.5)
    buf = io.BytesIO()
    fig.savefig(buf, format="svg", bbox_inches="tight", pad_inches=0.02, transparent=True)
    plt.close(fig)
    svg = buf.getvalue().decode()
    m = re.search(r'width="([\d.]+)pt" height="([\d.]+)pt"', svg)
    w, h = float(m.group(1)), float(m.group(2))
    data = base64.b64encode(svg.encode()).decode()
    tall = h > 20
    return (f'<img class="math{" tall" if tall else ""}" alt="{html.escape(tex)}" '
            f'style="height:{h * 1.333 / 16:.2f}em" src="data:image/svg+xml;base64,{data}">')


src = re.sub(r"<script[^>]*>[^<]*</script>\s*", "", src)          # MathJax 제거
src = re.sub(r"\\\((.+?)\\\)", lambda m: tex_svg(m.group(1)), src)
src = src.replace("</style>", "img.math{vertical-align:middle;margin:0 1px}"
                  "img.math.tall{vertical-align:middle}"
                  "@media (prefers-color-scheme:dark){img.math{filter:invert(.92)}}</style>")

# 그림 내장
def embed(m):
    data = base64.b64encode((OUT / m.group(1)).read_bytes()).decode()
    return "data:image/png;base64," + data
src = re.sub(r"\{\{IMG:([^}]+)\}\}", embed, src)

(DOCS / "manual.html").write_text(src, encoding="utf-8")
print("written", DOCS / "manual.html", f"{len(src)/1024:.0f} KB", "tests rc", p.returncode)
