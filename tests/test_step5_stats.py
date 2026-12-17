"""Step 5: repeatability, Gage, factorial, JMP script, PDF, and the workbench module."""

from pathlib import Path

import pymupdf
import pytest

from src import ingest, metrology_stats

pytestmark = pytest.mark.data


def test_trace_retrace_is_nanometres(catalog):
    rep = metrology_stats.repeatability(catalog)
    brass = rep[(rep["sample"] == "Brass") & (rep["comparison"] == "trace vs retrace")].iloc[0]
    assert 5 < brass["rmse_nm"] < 25
    assert brass["median_abs_nm"] < brass["rmse_nm"]


def test_gage_and_factorial(catalog):
    grr = metrology_stats.gage_rr(catalog)
    assert grr["summary"]["methods"] == 4
    assert 0 < grr["summary"]["pct_grr"] < 100
    assert grr["summary"]["ndc"] > 1
    doe = metrology_stats.factorial(catalog)
    assert len(doe["runs"]) == 16
    assert {"registration", "damping", "quadrants"} <= set(doe["effects"]["term"])
    assert doe["spec_nm"] == 50


def test_jsl_mentions_the_chart_and_the_limit(tmp_path, catalog):
    metrology_stats.write_jsl(tmp_path / "open_in_jmp.jsl")
    text = (tmp_path / "open_in_jmp.jsl").read_text()
    assert "Variability Chart" in text and "USL(50)" in text and "Fit Model" in text


def test_pdf_is_two_pages():
    from report.build_pdf import build

    path = build()
    doc = pymupdf.open(path)
    assert doc.page_count == 2
    text = "\n".join(p.get_text() for p in doc)
    assert "comparative measurements" in text
    assert "quarantined" in text.lower()
    assert "mdB" not in text and "dB" not in text


def test_app_imports():
    import app
    assert app.app is not None
