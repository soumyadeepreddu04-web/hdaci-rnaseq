#!/usr/bin/env python3
from pathlib import Path

import typst

ROOT = Path(__file__).resolve().parents[1]

typst.compile(
    str(ROOT / "report" / "report.typ"),
    output=str(ROOT / "report" / "hdaci_rnaseq_report.pdf"),
    root=str(ROOT),
)
print("wrote report/hdaci_rnaseq_report.pdf")
