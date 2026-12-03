"""Unit, Rust-vs-Python equivalence, coexistence, and doctor/budget tests for kd-ragtag."""

from __future__ import annotations

import json
import os
import random
import subprocess
import sys
from pathlib import Path

import pytest

import kd_ragtag
from kd_ragtag.budget import aligner_family, parse_memory_budget, plan_memory_budget
from kd_ragtag.cli import main as cli_main
from kd_ragtag.utilities.ContigAlignment import ContigAlignment, read_paf_contig_alignments
from kd_ragtag.utilities.utilities import summarize_planesweep


def test_backend_info_and_version() -> None:
    assert kd_ragtag.__version__ == "0.1.0rc2"
    info = kd_ragtag.backend_info()
    assert info["libhts_linked"] is False
    if os.environ.get("KD_RAGTAG_FORCE_PYTHON") == "1":
        assert info["active"] == "python"
    else:
        assert info["rust_available"] is True
        assert info["active"] == "rust"
        assert info["abi3"] is True


def test_doctor_cli_json(capsys: pytest.CaptureFixture[str]) -> None:
    rc = cli_main(["--doctor", "--json", "--memory-budget", "1G"])
    assert rc == 0
    out = capsys.readouterr().out
    doc = json.loads(out)
    assert doc["tool"] == "kd-ragtag"
    assert doc["codename"] == "SetterScaf"
    assert doc["version"] == "0.1.0rc2"
    assert doc["upstream_version"] == "v2.1.1"
    assert doc["memory_budget_bytes"] == 1024**3
    assert doc["backend"]["libhts_linked"] is False


def test_invalid_memory_budget_exits_cleanly(capsys: pytest.CaptureFixture[str]) -> None:
    for bad_argv in (
        ["--memory-budget", "bogus_xyz", "--doctor"],
        ["--memory-budget", "bogus_xyz"],
        ["scaffold", "--memory-budget", "bogus_xyz"],
    ):
        rc = cli_main(bad_argv)
        captured = capsys.readouterr()
        assert rc == 2
        assert "Traceback" not in captured.err
        assert "kd-ragtag: error:" in captured.err


def test_aligner_family_and_budget_forwarding() -> None:
    assert aligner_family("minimap2") == "minimap2"
    assert aligner_family("/opt/kairyu/kd-minimap2") == "minimap2"
    assert aligner_family("/opt/kairyu/whippetmap") == "minimap2"
    assert aligner_family("kd-mummer4") == "nucmer"
    assert aligner_family("nucmer") == "nucmer"
    assert parse_memory_budget("512M") == 512 * 1024 * 1024

    plan_kd = plan_memory_budget("512M", "/usr/local/bin/kd-minimap2", 8, "-x asm5")
    assert plan_kd.forward_budget_flag is True
    assert plan_kd.recommended_threads == 2
    assert "--memory-budget" in plan_kd.mm2_extra_flags

    plan_stock = plan_memory_budget("512M", "/usr/bin/minimap2", 8, "-x asm5")
    assert plan_stock.forward_budget_flag is False
    assert "-I" in plan_stock.mm2_extra_flags
    assert "-K" in plan_stock.mm2_extra_flags


def test_rust_vs_python_equivalence_randomized(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    rng = random.Random(20261130)
    for _ in range(30):
        n = rng.randint(2, 40)
        qs, qe, rs, re_, st, rh, rl, rm, al, mq = [], [], [], [], [], [], [], [], [], []
        for _ in range(n):
            a = rng.randint(0, 50000)
            b = a + rng.randint(500, 15000)
            c = rng.randint(0, 200000)
            d = c + rng.randint(500, 15000)
            qs.append(a)
            qe.append(b)
            rs.append(c)
            re_.append(d)
            st.append(rng.choice(["+", "-"]))
            rh.append(rng.choice(["chr1", "chr2"]))
            rl.append(500000)
            ln = d - c
            rm.append(int(ln * 0.95))
            al.append(ln)
            mq.append(rng.choice([0, 20, 40, 60]))

        lines = list(zip(qs, qe))
        monkeypatch.delenv("KD_RAGTAG_FORCE_PYTHON", raising=False)
        ps_rust = summarize_planesweep(lines, 1000, keep_small_uniques=True)
        ca_rust = ContigAlignment("q", 100000, list(qs), list(qe), list(st), list(rh), list(rl), list(rs), list(re_), list(rm), list(al), list(mq))
        m_rust = ca_rust.merge_alns(merge_dist=100000, careful_merge=True)

        monkeypatch.setenv("KD_RAGTAG_FORCE_PYTHON", "1")
        ps_py = summarize_planesweep(lines, 1000, keep_small_uniques=True)
        ca_py = ContigAlignment("q", 100000, list(qs), list(qe), list(st), list(rh), list(rl), list(rs), list(re_), list(rm), list(al), list(mq))
        m_py = ca_py.merge_alns(merge_dist=100000, careful_merge=True)

        assert ps_rust == ps_py
        assert str(m_rust) == str(m_py)
        assert m_rust.best_ref_header == m_py.best_ref_header
        assert m_rust.orientation == m_py.orientation
        assert m_rust.grouping_confidence == pytest.approx(m_py.grouping_confidence)
        assert m_rust.location_confidence == pytest.approx(m_py.location_confidence)
        assert m_rust.orientation_confidence == pytest.approx(m_py.orientation_confidence)

    # PAF reader equivalence
    paf = tmp_path / "sample.paf"
    paf.write_text(
        "ctg1\t50000\t100\t12000\t+\tchr1\t200000\t1000\t12900\t11500\t11900\t60\ttp:A:P\n"
        "ctg1\t50000\t13000\t25000\t+\tchr1\t200000\t14000\t26000\t11800\t12000\t60\ttp:A:P\n"
        "ctg2\t30000\t0\t28000\t-\tchr2\t150000\t5000\t33000\t27000\t28000\t55\ttp:A:P\n",
        encoding="utf-8",
    )
    monkeypatch.delenv("KD_RAGTAG_FORCE_PYTHON", raising=False)
    g_rust = read_paf_contig_alignments(str(paf), set(), set())
    monkeypatch.setenv("KD_RAGTAG_FORCE_PYTHON", "1")
    g_py = read_paf_contig_alignments(str(paf), set(), set())
    assert list(g_rust.keys()) == list(g_py.keys())
    for k in g_rust:
        assert str(g_rust[k]) == str(g_py[k])
