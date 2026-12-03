"""Diagnostics (--doctor [--json]) for kd-compleasm (SpanielQC)."""

from __future__ import annotations

import json
import sys
from typing import Any, Optional

import pandas as pd

from ._version import __codename__, __upstream_commit__, __upstream_version__, __version__
from .budget import (
    MAX_SAFE_MODIMISER_BIT,
    collect_host_memory,
    plan_miniprot_budget,
    resolve_hmmsearch,
    resolve_miniprot,
    resolve_sepp,
    supports_kairyu_miniprot_budget,
)


def run_doctor(
    memory_budget: Optional[str] = None,
    assembly_path: Optional[str] = None,
    threads: int = 4,
) -> dict[str, Any]:
    host = collect_host_memory()
    mp = resolve_miniprot()
    hm = resolve_hmmsearch()
    sp = resolve_sepp()

    plan_dict: Optional[dict[str, Any]] = None
    if memory_budget:
        plan = plan_miniprot_budget(memory_budget, mp, assembly_path, threads, host)
        plan_dict = {
            "raw": plan.raw,
            "budget_bytes": plan.budget_bytes,
            "estimated_genome_bytes": plan.estimated_genome_bytes,
            "recommended_threads": plan.recommended_threads,
            "selected_m_bit": plan.selected_m_bit,
            "max_safe_m_bit": MAX_SAFE_MODIMISER_BIT,
            "forward_memory_budget": plan.forward_memory_budget,
            "miniprot_extra_args": list(plan.miniprot_extra_args),
            "partition_advisory": plan.partition_advisory,
            "summary": plan.summary,
        }

    return {
        "tool": "kd-compleasm",
        "codename": __codename__,
        "version": __version__,
        "upstream_version": __upstream_version__,
        "upstream_commit": __upstream_commit__,
        "python": sys.version.split()[0],
        "pandas": pd.__version__,
        "os": host.os_name,
        "arch": host.arch,
        "cpu_cores": host.cpu_cores,
        "physical_ram_bytes": host.physical_ram_bytes,
        "cgroup_limit_bytes": host.cgroup_limit_bytes,
        "effective_ram_bytes": host.effective_ram_bytes,
        "tools": {
            "miniprot": mp,
            "miniprot_kairyu_budget": supports_kairyu_miniprot_budget(mp),
            "hmmsearch": hm,
            "run_sepp": sp,
        },
        "memory_budget_plan": plan_dict,
    }


def print_doctor(report: dict[str, Any], as_json: bool = False) -> None:
    if as_json:
        print(json.dumps(report, indent=2))
        return
    phys_gib = report["physical_ram_bytes"] / (1024.0**3)
    eff_gib = report["effective_ram_bytes"] / (1024.0**3)
    t = report["tools"]
    print(f"kd-compleasm {report['version']} ({report['codename']}; upstream compleasm v{report['upstream_version']})")
    print(f"  OS / Arch:         {report['os']} / {report['arch']} (Python {report['python']}, pandas {report['pandas']})")
    print(f"  CPU cores:         {report['cpu_cores']}")
    print(f"  Physical RAM:      {phys_gib:.2f} GiB (effective: {eff_gib:.2f} GiB)")
    print(f"  Miniprot:          {t['miniprot'] or 'NOT FOUND'} (kairyu_budget={t['miniprot_kairyu_budget']})")
    print(f"  HMMER hmmsearch:   {t['hmmsearch'] or 'NOT FOUND'}")
    print(f"  SEPP (optional):   {t['run_sepp'] or 'not installed'}")
    if report["memory_budget_plan"]:
        print(f"  Budget plan:       {report['memory_budget_plan']['summary']}")
