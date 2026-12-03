"""Unified CLI entrypoint for kd-compleasm (SpanielQC)."""

from __future__ import annotations

import sys
from typing import Optional

from ._version import __codename__, __upstream_version__, __version__
from .budget import parse_memory_budget
from .doctor import print_doctor, run_doctor
from . import engine


def _extract_memory_budgets(args: list[str]) -> list[str]:
    values: list[str] = []
    i = 0
    while i < len(args):
        tok = args[i]
        if tok == "--memory-budget":
            if i + 1 >= len(args):
                raise ValueError("--memory-budget requires a SIZE argument (e.g. 512M, 2G, auto)")
            values.append(args[i + 1])
            i += 2
            continue
        if tok.startswith("--memory-budget="):
            values.append(tok.split("=", 1)[1])
        i += 1
    return values


def main(argv: Optional[list[str]] = None) -> int:
    raw_args = list(sys.argv[1:] if argv is None else argv)

    try:
        for raw_budget in _extract_memory_budgets(raw_args):
            parse_memory_budget(raw_budget)
    except ValueError as exc:
        sys.stderr.write(f"kd-compleasm: error: {exc}\n")
        return 2

    # Handle top-level --doctor [--json] [--memory-budget SIZE] [-a ASSEMBLY] [-t THREADS]
    if "--doctor" in raw_args:
        as_json = "--json" in raw_args
        budget: Optional[str] = None
        assembly: Optional[str] = None
        threads = 4
        i = 0
        try:
            while i < len(raw_args):
                tok = raw_args[i]
                if tok == "--memory-budget" and i + 1 < len(raw_args):
                    budget = raw_args[i + 1]
                    i += 2
                elif tok.startswith("--memory-budget="):
                    budget = tok.split("=", 1)[1]
                    i += 1
                elif tok in {"-a", "--assembly", "--assembly_path"} and i + 1 < len(raw_args):
                    assembly = raw_args[i + 1]
                    i += 2
                elif tok in {"-t", "--threads"} and i + 1 < len(raw_args):
                    threads = int(raw_args[i + 1])
                    i += 2
                else:
                    i += 1
            report = run_doctor(memory_budget=budget, assembly_path=assembly, threads=threads)
        except ValueError as exc:
            sys.stderr.write(f"kd-compleasm: error: {exc}\n")
            return 2
        print_doctor(report, as_json=as_json)
        return 0

    if raw_args and raw_args[0] in {"-v", "--version"}:
        print(f"kd-compleasm {__version__} ({__codename__}; upstream compleasm v{__upstream_version__})")
        return 0

    # Support top-level --memory-budget SIZE before subcommand
    top_budget: Optional[str] = None
    forwarded: list[str] = []
    i = 0
    subcommand_seen = False
    while i < len(raw_args):
        tok = raw_args[i]
        if not subcommand_seen and tok == "--memory-budget" and i + 1 < len(raw_args):
            top_budget = raw_args[i + 1]
            i += 2
            continue
        if not subcommand_seen and tok.startswith("--memory-budget="):
            top_budget = tok.split("=", 1)[1]
            i += 1
            continue
        if not tok.startswith("-"):
            subcommand_seen = True
        forwarded.append(tok)
        i += 1

    if top_budget and forwarded and forwarded[0] in {"run", "miniprot"}:
        if "--memory-budget" not in forwarded and not any(a.startswith("--memory-budget=") for a in forwarded):
            forwarded.extend(["--memory-budget", top_budget])

    saved = sys.argv
    try:
        sys.argv = ["kd-compleasm", *forwarded]
        engine.main()
    finally:
        sys.argv = saved
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
