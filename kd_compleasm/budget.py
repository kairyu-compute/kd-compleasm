"""Host RAM/cgroup detection, Kairyu tool resolution, and sensitivity-safe --memory-budget planning."""

from __future__ import annotations

import os
import platform
import re
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

KAIRYU_MINIPROT_NAMES = {"kd-miniprot", "vizslaprot"}
MAX_SAFE_MODIMISER_BIT = 3  # Real-data mammalian Pareto optimum (-M 3); -M 4 increases DP scratch RAM and drops sensitivity


@dataclass(frozen=True)
class HostMemory:
    os_name: str
    arch: str
    cpu_cores: int
    physical_ram_bytes: int
    cgroup_limit_bytes: int
    effective_ram_bytes: int


@dataclass(frozen=True)
class MiniprotBudgetPlan:
    raw: str
    budget_bytes: int
    estimated_genome_bytes: int
    estimated_m1_ram_bytes: int
    recommended_threads: int
    threads_capped: bool
    selected_m_bit: int
    forward_memory_budget: bool
    miniprot_extra_args: tuple[str, ...]
    partition_advisory: bool
    summary: str


def _detect_physical_ram_bytes() -> int:
    sys_name = platform.system()
    if sys_name == "Darwin":
        try:
            out = subprocess.check_output(["sysctl", "-n", "hw.memsize"], text=True).strip()
            return int(out)
        except Exception:
            return 0
    if sys_name == "Linux":
        try:
            with open("/proc/meminfo", "r", encoding="utf-8") as fh:
                for line in fh:
                    if line.startswith("MemTotal:"):
                        return int(line.split()[1]) * 1024
        except Exception:
            return 0
    return 0


def _detect_cgroup_limit_bytes() -> int:
    if platform.system() != "Linux":
        return 0
    for path in ("/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory/memory.limit_in_bytes"):
        try:
            txt = Path(path).read_text(encoding="utf-8").strip()
            if txt and txt != "max":
                val = int(txt)
                if 0 < val < (1 << 50):
                    return val
        except Exception:
            continue
    return 0


def collect_host_memory() -> HostMemory:
    phys = _detect_physical_ram_bytes()
    cg = _detect_cgroup_limit_bytes()
    if phys > 0 and cg > 0:
        eff = min(phys, cg)
    elif cg > 0:
        eff = cg
    else:
        eff = phys
    return HostMemory(
        os_name=platform.system(),
        arch=platform.machine().lower(),
        cpu_cores=os.cpu_count() or 1,
        physical_ram_bytes=phys,
        cgroup_limit_bytes=cg,
        effective_ram_bytes=eff,
    )


def parse_memory_budget(raw: str, host: Optional[HostMemory] = None) -> int:
    if not raw or not raw.strip():
        raise ValueError("Empty --memory-budget value")
    s = raw.strip().lower()
    if s == "auto":
        h = host or collect_host_memory()
        if h.effective_ram_bytes > 0:
            return max(256 * 1024 * 1024, (h.effective_ram_bytes * 3) // 4)
        return 4 * 1024 * 1024 * 1024

    m = re.fullmatch(r"([0-9]+(?:\.[0-9]+)?)\s*(b|k|kb|kib|m|mb|mib|g|gb|gib|t|tb|tib)?", s)
    if not m:
        raise ValueError(
            f"Invalid --memory-budget '{raw}'. Expected size like 384M, 2G, 4GiB, or auto."
        )
    num = float(m.group(1))
    unit = m.group(2) or "b"
    if num <= 0:
        raise ValueError(f"--memory-budget must be positive, got '{raw}'")
    mult = {
        "b": 1,
        "k": 1024,
        "kb": 1024,
        "kib": 1024,
        "m": 1024**2,
        "mb": 1024**2,
        "mib": 1024**2,
        "g": 1024**3,
        "gb": 1024**3,
        "gib": 1024**3,
        "t": 1024**4,
        "tb": 1024**4,
        "tib": 1024**4,
    }[unit]
    total = int(num * mult)
    if total < 64 * 1024 * 1024:
        raise ValueError(f"--memory-budget must be at least 64M, got '{raw}'")
    return total


def _sibling_kairyu_candidates(pkg_dirs: tuple[str, ...], names: tuple[str, ...]) -> list[Path]:
    out: list[Path] = []
    env_bin = os.environ.get("KAIRYU_BIN_DIR")
    if env_bin:
        for nm in names:
            out.append(Path(env_bin) / nm)
    here = Path(__file__).resolve()
    for parent in here.parents:
        proj_dir = parent / "projects"
        if proj_dir.is_dir():
            for pkg in pkg_dirs:
                for nm in names:
                    out.append(proj_dir / pkg / "dist" / nm)
            break
    return out


def resolve_miniprot(explicit_path: Optional[str] = None) -> Optional[str]:
    """Resolve miniprot executable, automatically binding Kairyu kd-miniprot / vizslaprot first."""
    if explicit_path:
        return explicit_path
    order = ("kd-miniprot", "vizslaprot", "miniprot")
    pkg_dirs = ("kd-miniprot", "vizslaprot")
    for nm in order:
        found = shutil.which(nm)
        if found:
            return found
        for cand in _sibling_kairyu_candidates(pkg_dirs, (nm,)):
            if cand.is_file() and os.access(cand, os.X_OK):
                return str(cand)
    return None


def resolve_hmmsearch(explicit_path: Optional[str] = None) -> Optional[str]:
    if explicit_path:
        return explicit_path
    order = ("hmmsearch", "kd-hmmer")
    pkg_dirs = ("kd-hmmer",)
    for nm in order:
        found = shutil.which(nm)
        if found:
            return found
        for cand in _sibling_kairyu_candidates(pkg_dirs, (nm,)):
            if cand.is_file() and os.access(cand, os.X_OK):
                return str(cand)
    return None


def resolve_sepp(explicit_path: Optional[str] = None) -> Optional[str]:
    if explicit_path:
        return explicit_path
    return shutil.which("run_sepp.py")


def supports_kairyu_miniprot_budget(miniprot_path: Optional[str]) -> bool:
    if not miniprot_path:
        return False
    return os.path.basename(miniprot_path) in KAIRYU_MINIPROT_NAMES


def estimate_assembly_bytes(assembly_path: Optional[str]) -> int:
    if not assembly_path:
        return 0
    try:
        sz = os.path.getsize(assembly_path)
    except OSError:
        return 0
    return sz * 3 if assembly_path.endswith(".gz") else sz


def plan_miniprot_budget(
    budget_raw: str,
    miniprot_path: Optional[str],
    assembly_path: Optional[str],
    requested_threads: int,
    host: Optional[HostMemory] = None,
) -> MiniprotBudgetPlan:
    """Plan sensitivity-safe miniprot flags honoring the mammalian -M 3 Pareto optimum.

    Real-data qualification on 61.17 Mb mouse chr19 (GRCm39 -> CAST/EiJ, 2,293 proteins)
    showed peak RAM drops from 601.2 MiB (-M 1) to 325.9 MiB (-M 3, 98.65% mapped), while
    coarser -M 4 increases DP scratch RAM back up to 486.3 MiB and drops sensitivity to 92.02%.
    Therefore kd-compleasm never auto-selects -M > 3.
    """
    h = host or collect_host_memory()
    budget_bytes = parse_memory_budget(budget_raw, h)
    budget_mib = max(64, budget_bytes // (1024 * 1024))
    genome_bytes = estimate_assembly_bytes(assembly_path)

    # Empirical Kairyu kd-miniprot (VizslaProt) peak RAM model:
    # -M 1: ~96 MiB base + ~9 * G_bytes (2 Mb -> 84 MiB, 20 Mb -> 225 MiB, 61 Mb -> 601 MiB)
    # -M 2: ~64 MiB base + ~5.5 * G_bytes
    # -M 3: ~48 MiB base + ~4.5 * G_bytes (mammalian Pareto optimum: 61 Mb -> 326 MiB)
    est_m1 = (96 * 1024 * 1024) + (genome_bytes * 9)
    est_m2 = (64 * 1024 * 1024) + int(genome_bytes * 5.5)
    est_m3 = (48 * 1024 * 1024) + int(genome_bytes * 4.5)

    is_kairyu = supports_kairyu_miniprot_budget(miniprot_path)
    partition_advisory = False
    extra: list[str] = []
    forward_mb = False

    if genome_bytes == 0 or budget_bytes >= est_m1:
        selected_m = 1
        if is_kairyu:
            # Forward --memory-budget directly when it comfortably fits at full sensitivity (-M 1)
            extra.extend(["--memory-budget", f"{budget_mib}M"])
            forward_mb = True
    elif budget_bytes >= est_m2:
        selected_m = 2
        extra.extend(["-M", "2"])
    else:
        selected_m = MAX_SAFE_MODIMISER_BIT  # Cap at -M 3 (mammalian Pareto optimum), never -M 4+
        extra.extend(["-M", str(selected_m)])
        if budget_bytes < est_m3:
            partition_advisory = True

    # Bound concurrency cleanly when budget is tight (reserve ~192 MiB headroom per worker thread)
    max_t = max(1, int(budget_mib // 192))
    rec_threads = max(1, min(requested_threads, max_t))
    threads_capped = rec_threads < requested_threads

    summary = (
        f"budget={budget_mib}M, est_genome={genome_bytes / (1024.0**2):.2f} MiB, "
        f"selected=-M {selected_m}, threads={requested_threads}->{rec_threads}"
    )
    if forward_mb:
        summary += f", forwarded --memory-budget {budget_mib}M to {os.path.basename(miniprot_path or '')}"
    if partition_advisory:
        summary += " (advisory: capped at -M 3 mammalian Pareto optimum; split assembly contigs for stricter RAM caps)"

    return MiniprotBudgetPlan(
        raw=budget_raw,
        budget_bytes=budget_bytes,
        estimated_genome_bytes=genome_bytes,
        estimated_m1_ram_bytes=est_m1,
        recommended_threads=rec_threads,
        threads_capped=threads_capped,
        selected_m_bit=selected_m,
        forward_memory_budget=forward_mb,
        miniprot_extra_args=tuple(extra),
        partition_advisory=partition_advisory,
        summary=summary,
    )
