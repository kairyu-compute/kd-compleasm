#!/usr/bin/env python3
"""Differential parity suite: stock compleasm v0.2.10 vs kd-compleasm 0.1.0rc1 (SpanielQC)."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import random
import stat
import subprocess
import sys
import tempfile
from pathlib import Path

CODON_TABLE = {
    "A": "GCT", "C": "TGC", "D": "GAC", "E": "GAA", "F": "TTC",
    "G": "GGT", "H": "CAC", "I": "ATC", "K": "AAG", "L": "CTG",
    "M": "ATG", "N": "AAC", "P": "CCG", "Q": "CAG", "R": "CGT",
    "S": "TCT", "T": "ACC", "V": "GTT", "W": "TGG", "Y": "TAC",
}
AMINO_ACIDS = list(CODON_TABLE.keys())


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run_cmd(cmd: list[str], env_extra: dict[str, str] | None = None) -> None:
    env = os.environ.copy()
    if env_extra:
        env.update(env_extra)
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env)
    if proc.returncode != 0:
        raise RuntimeError(
            f"Command failed (rc={proc.returncode}): {' '.join(cmd)}\n"
            f"STDOUT:\n{proc.stdout.decode('utf-8', errors='replace')}\n"
            f"STDERR:\n{proc.stderr.decode('utf-8', errors='replace')}"
        )


def assert_file_equal(label: str, stock_p: Path, kd_p: Path) -> None:
    sb = stock_p.read_bytes()
    kb = kd_p.read_bytes()
    if sb != kb:
        raise AssertionError(
            f"Parity mismatch in {label} ({stock_p.name}): "
            f"stock={len(sb)}B ({sha256_file(stock_p)[:12]}) != kd={len(kb)}B ({sha256_file(kd_p)[:12]})"
        )
    print(f"[PASS] {label} ({stock_p.name}): 0 byte diffs ({len(kb)} bytes, sha256={sha256_file(kd_p)[:12]})")


def prot_to_dna(prot: str) -> str:
    return "".join(CODON_TABLE[aa] for aa in prot) + "TAA"


def create_mock_hmmsearch(path: Path) -> None:
    """Create a deterministic HMMER3-compatible mock hmmsearch emitting exact --domtblout lines."""
    script = f"""#!{sys.executable}
import sys
from pathlib import Path

args = sys.argv[1:]
if "-h" in args or "--help" in args:
    print("mock hmmsearch (HMMER3 domtblout compatible)")
    sys.exit(0)

domtbl = None
pos = []
i = 0
while i < len(args):
    if args[i] == "--domtblout":
        domtbl = args[i + 1]
        i += 2
    elif args[i] == "--cpu":
        i += 2
    else:
        pos.append(args[i])
        i += 1

hmm_path = Path(pos[0])
seq_arg = pos[1]
hmm_meta = dict(ln.strip().split("\\t", 1) for ln in hmm_path.read_text(encoding="utf-8").splitlines() if "\\t" in ln)
qname = hmm_meta["NAME"]
qlen = int(hmm_meta["LENG"])

if seq_arg == "-":
    raw = sys.stdin.read()
else:
    raw = Path(seq_arg).read_text(encoding="utf-8")

seqs = []
cur_name = None
cur_seq = []
for ln in raw.splitlines():
    ln = ln.strip()
    if not ln:
        continue
    if ln.startswith(">"):
        if cur_name is not None:
            seqs.append((cur_name, "".join(cur_seq)))
        cur_name = ln[1:].split()[0]
        cur_seq = []
    else:
        cur_seq.append(ln)
if cur_name is not None:
    seqs.append((cur_name, "".join(cur_seq)))

out_lines = ["# mock hmmsearch domtblout\\n"]
for tname, seq in seqs:
    tlen = len(seq)
    if tlen < 20:
        continue
    # Match when BUSCO id prefix matches query name (or protein mode target starts with query name)
    prefix = tname.split("|", 1)[0].split("_", 1)[0]
    if prefix != qname and prefix.split("at")[0] != qname.split("at")[0]:
        continue
    aln_len = min(qlen, tlen)
    score = round(1.8 * aln_len, 1)
    # 23 whitespace-delimited columns matching real HMMER3 --domtblout
    cols = [
        tname, "-", str(tlen), qname, "-", str(qlen),
        "1e-50", f"{{score:.1f}}", "0.0", "1", "1",
        "1e-50", "1e-50", f"{{score:.1f}}", "0.0",
        "1", str(aln_len), "1", str(aln_len), "1", str(aln_len),
        "0.99", "-",
    ]
    out_lines.append(" ".join(cols) + "\\n")

Path(domtbl).write_text("".join(out_lines), encoding="utf-8")
"""
    path.write_text(script, encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


def build_mock_busco_fixture(tmp: Path) -> tuple[Path, Path, Path, Path]:
    """Create a realistic mock odb12 BUSCO lineage + genome with S, D, F, and M genes + protein FASTA."""
    rng = random.Random(20261130)
    bases = "ACGT"
    lib_dir = tmp / "mb_downloads"
    lineage = "mock_odb12"
    lin_dir = lib_dir / lineage
    hmms_dir = lin_dir / "hmms"
    hmms_dir.mkdir(parents=True)
    (lib_dir / "placement_files").mkdir(parents=True)
    (lib_dir / "placement_files.done").write_text("", encoding="utf-8")
    (lib_dir / "eukaryota_odb12.done").write_text("", encoding="utf-8")
    (lib_dir / f"{lineage}.done").write_text("", encoding="utf-8")
    (lib_dir / "file_versions.tsv").write_text(
        f"eukaryota_odb12\t2024-01-01\t00000000000000000000000000000000\teukaryota\tlineages\n"
        f"{lineage}\t2024-01-01\t00000000000000000000000000000000\tmock\tlineages\n",
        encoding="utf-8",
    )

    def spacer(n: int) -> str:
        return "".join(rng.choice(bases) for _ in range(n))

    def intron(n: int) -> str:
        return "GT" + "".join(rng.choice(bases) for _ in range(n - 4)) + "AG"

    def make_protein(length: int) -> str:
        return "M" + "".join(rng.choice(AMINO_ACIDS) for _ in range(length - 1))

    genes = []
    for idx in range(1, 9):
        busco_id = f"{10000 + idx}at100"
        prot = make_protein(240)
        genes.append((busco_id, prot))

    # Build genome:
    # genes 1..4: Single-copy multi-exon genes
    # gene 5: Duplicated (2 complete copies at different loci)
    # gene 6: Fragmented (only 110 aa present)
    # genes 7..8: Missing from genome
    chr1_parts = [spacer(2000)]
    for idx in range(4):
        _, prot = genes[idx]
        ex1 = prot_to_dna(prot[:120])[:-3]
        ex2 = prot_to_dna(prot[120:])
        chr1_parts.extend([ex1, intron(240), ex2, spacer(3000)])

    # Duplicated gene 5 (two full copies)
    _, prot5 = genes[4]
    chr1_parts.extend([prot_to_dna(prot5), spacer(4000), prot_to_dna(prot5), spacer(3000)])

    # Fragmented gene 6 (first 110 aa only)
    _, prot6 = genes[5]
    chr1_parts.extend([prot_to_dna(prot6[:110]), spacer(2000)])

    genome_fa = tmp / "mock_genome.fa"
    genome_fa.write_text(f">chr1\n{''.join(chr1_parts)}\n", encoding="utf-8")

    refseq_lines = []
    scores_lines = []
    lengths_lines = []
    query_prots_lines = []
    for idx, (bid, prot) in enumerate(genes):
        refseq_lines.append(f">{bid}_1\n{prot}\n")
        scores_lines.append(f"{bid}\t80.0\n")
        lengths_lines.append(f"{bid}\t{len(prot)}\t15.0\n")
        (hmms_dir / f"{bid}.hmm").write_text(f"NAME\t{bid}\nLENG\t{len(prot)}\n", encoding="utf-8")
        if idx < 4:
            query_prots_lines.append(f">{bid}_p1\n{prot}\n")
        elif idx == 4:
            query_prots_lines.append(f">{bid}_p1\n{prot}\n>{bid}_p2\n{prot}\n")
        elif idx == 5:
            query_prots_lines.append(f">{bid}_p1\n{prot[:110]}\n")

    (lin_dir / "refseq_db.faa").write_text("".join(refseq_lines), encoding="utf-8")
    (lin_dir / "scores_cutoff").write_text("".join(scores_lines), encoding="utf-8")
    (lin_dir / "lengths_cutoff").write_text("".join(lengths_lines), encoding="utf-8")
    (lin_dir / "dataset.cfg").write_text(
        "name=mock_odb12\ncreation_date=2024-01-01\nnumber_of_species=10\nnumber_of_BUSCOs=8\n",
        encoding="utf-8",
    )

    user_prots_fa = tmp / "user_proteins.faa"
    user_prots_fa.write_text("".join(query_prots_lines), encoding="utf-8")

    mock_hmm = tmp / "mock_hmmsearch"
    create_mock_hmmsearch(mock_hmm)
    return genome_fa, lib_dir, user_prots_fa, mock_hmm


def main() -> int:
    parser = argparse.ArgumentParser(description="Differential parity suite for kd-compleasm vs stock compleasm v0.2.10")
    parser.add_argument("--stock-cli", required=True, type=str)
    parser.add_argument("--kd-cli", required=True, type=str)
    parser.add_argument("--stock-miniprot", required=True, type=str)
    parser.add_argument("--kd-miniprot", required=True, type=str)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--real-genome", type=Path, default=None)
    parser.add_argument("--real-proteins", type=Path, default=None)
    args = parser.parse_args()

    # Check --doctor --json
    proc = subprocess.run([args.kd_cli, "--doctor", "--json", "--memory-budget", "2G"], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=True)
    doc = json.loads(proc.stdout)
    assert doc["tool"] == "kd-compleasm" and doc["version"].startswith("0.1.0rc")
    print(f"[PASS] --doctor verified: arch={doc['arch']}, miniprot={doc['tools']['miniprot']}")

    env_offline = {"KD_COMPLEASM_OFFLINE": "1", "PYTHONHASHSEED": "42"}

    with tempfile.TemporaryDirectory() as tmp_str:
        tmp = Path(tmp_str)
        genome_fa, lib_dir, user_prots_fa, mock_hmm = build_mock_busco_fixture(tmp)

        # 1. End-to-end `run` parity (default ThreadPoolExecutor, --memory-budget 1G, and KD_COMPLEASM_FORCE_MP=1)
        st_run = tmp / "stock_run"
        kd_run = tmp / "kd_run"
        kd_run_mb = tmp / "kd_run_mb"
        kd_run_mp = tmp / "kd_run_mp"

        run_cmd([
            args.stock_cli, "run", "-a", str(genome_fa), "-o", str(st_run),
            "-l", "mock", "-L", str(lib_dir), "--odb", "odb12", "-t", str(args.threads),
            "--miniprot_execute_path", args.stock_miniprot,
            "--hmmsearch_execute_path", str(mock_hmm),
        ], env_offline)

        run_cmd([
            args.kd_cli, "run", "-a", str(genome_fa), "-o", str(kd_run),
            "-l", "mock", "-L", str(lib_dir), "--odb", "odb12", "-t", str(args.threads),
            "--miniprot_execute_path", args.kd_miniprot,
            "--hmmsearch_execute_path", str(mock_hmm),
        ], env_offline)

        run_cmd([
            args.kd_cli, "--memory-budget", "1G", "run", "-a", str(genome_fa), "-o", str(kd_run_mb),
            "-l", "mock", "-L", str(lib_dir), "--odb", "odb12", "-t", str(args.threads),
            "--miniprot_execute_path", args.kd_miniprot,
            "--hmmsearch_execute_path", str(mock_hmm),
        ], env_offline)

        run_cmd([
            args.kd_cli, "run", "-a", str(genome_fa), "-o", str(kd_run_mp),
            "-l", "mock", "-L", str(lib_dir), "--odb", "odb12", "-t", str(args.threads),
            "--miniprot_execute_path", args.kd_miniprot,
            "--hmmsearch_execute_path", str(mock_hmm),
        ], {**env_offline, "KD_COMPLEASM_FORCE_MP": "1"})

        # Verify expected BUSCO classifications (S=4, D=1, F=1, M=2, N=8)
        summary_txt = (kd_run / "summary.txt").read_text(encoding="utf-8")
        assert "S:50.00%, 4" in summary_txt, f"Unexpected summary:\n{summary_txt}"
        assert "D:12.50%, 1" in summary_txt, f"Unexpected summary:\n{summary_txt}"
        assert "F:12.50%, 1" in summary_txt, f"Unexpected summary:\n{summary_txt}"
        assert "M:25.00%, 2" in summary_txt, f"Unexpected summary:\n{summary_txt}"
        assert "N:8" in summary_txt, f"Unexpected summary:\n{summary_txt}"

        for rel in (
            "summary.txt",
            "mock_odb12/miniprot_output.gff",
            "mock_odb12/full_table.tsv",
            "mock_odb12/full_table_busco_format.tsv",
            "mock_odb12/detected_genes.gff",
            "mock_odb12/translated_protein.fasta",
            "mock_odb12/gene_marker.fasta",
        ):
            assert_file_equal("run (ThreadPool default)", st_run / rel, kd_run / rel)
            assert_file_equal("run (--memory-budget 1G)", st_run / rel, kd_run_mb / rel)
            assert_file_equal("run (KD_COMPLEASM_FORCE_MP=1)", st_run / rel, kd_run_mp / rel)

        # 2. `analyze` subcommand parity (including --retrocopy)
        st_an = tmp / "stock_analyze"
        kd_an = tmp / "kd_analyze"
        gff_in = st_run / "mock_odb12/miniprot_output.gff"
        for cli, out_d in ((args.stock_cli, st_an), (args.kd_cli, kd_an)):
            run_cmd([
                cli, "analyze", "-g", str(gff_in), "-l", "mock", "-L", str(lib_dir),
                "--odb", "odb12", "-o", str(out_d), "-t", str(args.threads), "--retrocopy",
                "--hmmsearch_execute_path", str(mock_hmm),
            ], env_offline)
        for rel in ("summary.txt", "mock_odb12/full_table.tsv", "mock_odb12/full_table_busco_format.tsv"):
            assert_file_equal("analyze (--retrocopy)", st_an / rel, kd_an / rel)

        # 3. `protein` subcommand parity
        st_pr = tmp / "stock_protein"
        kd_pr = tmp / "kd_protein"
        for cli, out_d in ((args.stock_cli, st_pr), (args.kd_cli, kd_pr)):
            run_cmd([
                cli, "protein", "-p", str(user_prots_fa), "-l", "mock", "-L", str(lib_dir),
                "--odb", "odb12", "-o", str(out_d), "-t", str(args.threads),
                "--hmmsearch_execute_path", str(mock_hmm),
            ], env_offline)
        for rel in ("summary.txt", "full_table.tsv"):
            assert_file_equal("protein mode", st_pr / rel, kd_pr / rel)

        # 4. Space-in-path regression test (macOS/Linux safety where stock shlex.split fails)
        spaced = tmp / "dir with spaces"
        spaced.mkdir()
        spaced_genome = spaced / "my genome.fa"
        spaced_genome.write_bytes(genome_fa.read_bytes())
        spaced_out = spaced / "out dir"
        run_cmd([
            args.kd_cli, "miniprot", "-a", str(spaced_genome),
            "-p", str(lib_dir / "mock_odb12/refseq_db.faa"),
            "-o", str(spaced_out), "-t", str(args.threads),
            "--miniprot_execute_path", args.kd_miniprot,
            "--memory-budget", "512M",
        ], env_offline)
        assert_file_equal("space-in-path miniprot handoff", gff_in, spaced_out / "miniprot_output.gff")

        # 5. Optional real Canidae genome + proteome miniprot handoff parity
        if args.real_genome and args.real_proteins:
            st_mp = tmp / "real_stock_mp"
            kd_mp = tmp / "real_kd_mp"
            run_cmd([
                args.stock_cli, "miniprot", "-a", str(args.real_genome), "-p", str(args.real_proteins),
                "-o", str(st_mp), "-t", str(args.threads),
                "--miniprot_execute_path", args.stock_miniprot,
            ], env_offline)
            run_cmd([
                args.kd_cli, "miniprot", "--memory-budget", "512M",
                "-a", str(args.real_genome), "-p", str(args.real_proteins),
                "-o", str(kd_mp), "-t", str(args.threads),
                "--miniprot_execute_path", args.kd_miniprot,
            ], env_offline)
            assert_file_equal("real genome miniprot handoff", st_mp / "miniprot_output.gff", kd_mp / "miniprot_output.gff")

    print("All kd-compleasm differential parity checks passed with 0 diffs.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
