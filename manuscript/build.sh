#!/usr/bin/env bash
# Rebuild manuscript.docx and manuscript.pdf from manuscript.md.
# Needs: uv (fetches pandoc + python-docx on the fly) and LibreOffice (for the PDF).
set -euo pipefail
cd "$(dirname "$0")"
uv run -q --no-project --with pypandoc_binary --with python-docx python - <<'PY'
import os, tempfile, pypandoc
from docx import Document
from docx.shared import Pt, Cm
pandoc = pypandoc.get_pandoc_path()
ref = os.path.join(tempfile.mkdtemp(), "reference.docx")
os.system(f'"{pandoc}" -o "{ref}" --print-default-data-file reference.docx')
d = Document(ref)
for s in d.sections:
    s.left_margin = s.right_margin = s.top_margin = s.bottom_margin = Cm(2)
st = d.styles
for name, size in [("Normal", 11), ("Body Text", 11), ("First Paragraph", 11),
                   ("Compact", 9), ("Image Caption", 9.5), ("Table Caption", 9.5)]:
    st[name].font.name = "Calibri"; st[name].font.size = Pt(size)
d.save(ref)
pypandoc.convert_file("manuscript.md", "docx", outputfile="manuscript.docx",
                      extra_args=[f"--reference-doc={ref}", "--resource-path=."])
PY
soffice --headless --convert-to pdf manuscript.docx >/dev/null
echo "Built manuscript.docx and manuscript.pdf"
