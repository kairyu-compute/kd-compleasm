"""Unit tests for kd-compleasm (SpanielQC): doctor, sensitivity-safe -M 3 budget, tar safety, and GFF parsing."""

from __future__ import annotations

import io
import json
import tarfile
import warnings
from pathlib import Path

import pytest

import kd_compleasm
from kd_compleasm.budget import (
    MAX_SAFE_MODIMISER_BIT,
    parse_memory_budget,
    plan_miniprot_budget,
    supports_kairyu_miniprot_budget,
)
from kd_compleasm.cli import main as cli_main
from kd_compleasm.engine import MiniprotAlignmentParser, _safe_tar_extractall, _split_exec_cmd


def test_version_and_doctor_json(capsys: pytest.CaptureFixture[str]) -> None:
    assert kd_compleasm.__version__ == "0.1.0rc2"
    assert kd_compleasm.__upstream_version__ == "0.2.10"
    rc = cli_main(["--doctor", "--json", "--memory-budget", "2G"])
    assert rc == 0
    doc = json.loads(capsys.readouterr().out)
    assert doc["tool"] == "kd-compleasm"
    assert doc["codename"] == "SpanielQC"
    assert doc["version"] == "0.1.0rc2"
    assert doc["upstream_version"] == "0.2.10"
    assert doc["memory_budget_plan"]["max_safe_m_bit"] == MAX_SAFE_MODIMISER_BIT == 3


def test_invalid_memory_budget_exits_cleanly(capsys: pytest.CaptureFixture[str]) -> None:
    for bad_argv in (
        ["--memory-budget", "bogus_xyz", "--doctor"],
        ["--memory-budget", "bogus_xyz"],
        ["run", "--memory-budget", "bogus_xyz"],
    ):
        rc = cli_main(bad_argv)
        captured = capsys.readouterr()
        assert rc == 2
        assert "Traceback" not in captured.err
        assert "kd-compleasm: error:" in captured.err


def test_sensitivity_safe_budget_mammalian_m3_pareto(tmp_path: Path) -> None:
    # Simulate a 61 Mb mammalian chromosome (like real mouse GRCm39 / CAST chr19)
    fake_chr19 = tmp_path / "chr19_61mb.fa"
    with open(fake_chr19, "wb") as fh:
        fh.truncate(61 * 1024 * 1024)

    # Generous 2G budget -> fits at full sensitivity -M 1, forwards --memory-budget to kd-miniprot
    p_gen = plan_miniprot_budget("2G", "/opt/kairyu/kd-miniprot", str(fake_chr19), 8)
    assert p_gen.selected_m_bit == 1
    assert p_gen.forward_memory_budget is True
    assert "--memory-budget" in p_gen.miniprot_extra_args
    assert p_gen.partition_advisory is False

    # Tight 384M budget on 61 Mb -> selects mammalian Pareto optimum -M 3 (never -M 4)
    p_m3 = plan_miniprot_budget("384M", "/opt/kairyu/kd-miniprot", str(fake_chr19), 8)
    assert p_m3.selected_m_bit == 3
    assert p_m3.miniprot_extra_args == ("-M", "3")
    assert p_m3.recommended_threads == 2

    # Ultra-tight 128M budget on 61 Mb -> still caps at -M 3 (NEVER degrades to -M 4 where DP scratch rises)
    p_tight = plan_miniprot_budget("128M", "/opt/kairyu/vizslaprot", str(fake_chr19), 8)
    assert p_tight.selected_m_bit == 3
    assert p_tight.miniprot_extra_args == ("-M", "3")
    assert p_tight.partition_advisory is True
    assert p_tight.recommended_threads == 1

    # Stock miniprot must never receive --memory-budget
    p_stock = plan_miniprot_budget("2G", "/usr/bin/miniprot", str(fake_chr19), 4)
    assert supports_kairyu_miniprot_budget("/usr/bin/miniprot") is False
    assert "--memory-budget" not in p_stock.miniprot_extra_args
    assert parse_memory_budget("384M") == 384 * 1024 * 1024


def test_split_exec_cmd_preserves_spaces(tmp_path: Path) -> None:
    spaced_dir = tmp_path / "dir with spaces"
    spaced_dir.mkdir()
    fake_bin = spaced_dir / "kd-miniprot"
    fake_bin.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    assert _split_exec_cmd(str(fake_bin)) == [str(fake_bin)]


def test_safe_tar_extractall_no_deprecation_warning(tmp_path: Path) -> None:
    archive = tmp_path / "lineage.tar.gz"
    with tarfile.open(archive, "w:gz") as tf:
        data = b"10001at100\t50.0\n"
        ti = tarfile.TarInfo("mock_odb12/scores_cutoff")
        ti.size = len(data)
        tf.addfile(ti, io.BytesIO(data))

    out_dir = tmp_path / "extracted"
    out_dir.mkdir()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        with tarfile.open(archive, "r:gz") as tf:
            _safe_tar_extractall(tf, str(out_dir))
    dep_warns = [w for w in caught if issubclass(w.category, DeprecationWarning)]
    assert not dep_warns, f"Unexpected DeprecationWarning: {dep_warns}"
    assert (out_dir / "mock_odb12" / "scores_cutoff").read_text(encoding="utf-8") == "10001at100\t50.0\n"


def test_parse_miniprot_records_basic(tmp_path: Path) -> None:
    gff = tmp_path / "sample.gff"
    gff.write_text(
        "##gff-version 3\n"
        "##PAF\t10001at100_1\t100\t0\t100\t+\tchr1\t5000\t100\t400\t300\t300\t0\tAS:i:500\tms:i:500\tnp:i:100\tda:i:1\tdo:i:0\tcg:Z:100M\tcs:Z::100\n"
        "##STA\tM" + "A" * 99 + "\n"
        "chr1\tminiprot\tmRNA\t101\t400\t500\t+\t.\tID=MP000001;Rank=1;Identity=1.0000;Positive=1.0000;Target=10001at100_1 1 100\n"
        "chr1\tminiprot\tCDS\t101\t400\t500\t+\t0\tParent=MP000001;Rank=1;Identity=1.0000;Target=10001at100_1 1 100\n",
        encoding="utf-8",
    )
    recs = list(MiniprotAlignmentParser.parse_miniprot_records(str(gff)))
    assert len(recs) == 1
    assert recs[0].protein_name == "10001at100_1"
    assert recs[0].contig_name == "chr1"
    assert recs[0].score == 500
    assert len(recs[0].ata_seq) == 100
