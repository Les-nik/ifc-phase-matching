"""Builds index.html (one self-contained page) from src/ and data/. Usage: python build.py"""
import json
from pathlib import Path
here = Path(__file__).resolve().parent
d = json.loads((here/"data"/"fem20_250mT.json").read_text())
data = json.dumps({"nk": d["nk"], "nth": d["nth"], "dk": d["dk"], "b64": d["b64"]})
src = here/"src"
html = ((src/"head.html").read_text(encoding="utf-8") + (src/"results.html").read_text(encoding="utf-8")
        + f'<script type="application/json" id="femdata">{data}</script>\n'
        + "<script>\n" + (src/"core.js").read_text(encoding="utf-8") + "\n</script>\n<script>\n"
        + (src/"app.js").read_text(encoding="utf-8") + "</script>\n</body>\n</html>\n")
(here/"index.html").write_text(html, encoding="utf-8")
print("index.html:", len(html), "characters")
