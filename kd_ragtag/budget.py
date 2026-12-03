"""Host RAM/cgroup inspection, --memory-budget planning, and Kairyu aligner binding."""

from __future__ import annotations

import os
import platform
import re
import shlex
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Optional


MINIMAP2_FAMILY = {"minimap2", "kd-minimap2", "whippetmap"}
NUCMER_FAMILY = {"nucmer", "kd-mummer4"}
UNIMAP_FAMILY = {"unimap", "kd-unimap"}
KAIRYU_BUDGET_MINIMAP2 = {"kd-minimap2", "whippetmap"}


@dataclass(frozen=True)
class HostMemory:
    os_name: str
    arch: str
    cpu_cores: int
    physical_ram_bytes: int
    cgroup_limit_bytes: int
    effective_ram_bytes: int


@dataclass(frozen=True)
class MemoryBudgetPlan:
    raw: str
    budget_bytes: int
    recommended_threads: int
    threads_capped: bool
    forward_budget_flag: bool
    mm2_extra_flags: tuple[str, ...]
    scratch_note: str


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
            f"Invalid --memory-budget '{raw}'. Expected size like 512M, 2G, 4GiB, or auto."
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


def aligner_family(executable: str) -> str:
    base = os.path.basename(executable)
    if base in MINIMAP2_FAMILY:
        return "minimap2"
    if base in NUCMER_FAMILY:
        return "nucmer"
    if base in UNIMAP_FAMILY:
        return "unimap"
    raise ValueError(
        f"Unsupported aligner '{executable}'. Expected minimap2/kd-minimap2/whippetmap, "
        f"nucmer/kd-mummer4, or unimap."
    )


def _sibling_kairyu_candidates(names: tuple[str, ...]) -> list[Path]:
    """Check Kairyu-DNA workspace sibling dist directories if present (non-hardcoded relative walk)."""
    out: list[Path] = []
    env_bin = os.environ.get("KAIRYU_BIN_DIR")
    if env_bin:
        for nm in names:
            out.append(Path(env_bin) / nm)
    # Walk up parent directories looking for projects/<pkg>/dist/<bin>
    here = Path(__file__).resolve()
    for parent in here.parents:
        proj_dir = parent / "projects"
        if proj_dir.is_dir():
            for pkg_dir in ("kd-minimap2", "whippetmap", "kd-mummer4"):
                for nm in names:
                    out.append(proj_dir / pkg_dir / "dist" / nm)
            break
    return out


def resolve_aligner_executable(requested: str, prefer_kairyu: bool = True) -> str:
    """Resolve aligner executable, automatically binding Kairyu kd-minimap2/whippetmap or kd-mummer4."""
    # If caller gave an explicit path (contains /), honor it verbatim.
    if os.path.sep in requested or (os.path.altsep and os.path.altsep in requested):
        return requested

    fam = aligner_family(requested)
    # If caller explicitly named a specific tool like whippetmap or kd-minimap2, check PATH + sibling.
    if requested not in {"minimap2", "nucmer", "unimap"} or not prefer_kairyu:
        found = shutil.which(requested)
        if found:
            return found
        for cand in _sibling_kairyu_candidates((requested,)):
            if cand.is_file() and os.access(cand, os.X_OK):
                return str(cand)
        return requested

    if fam == "minimap2":
        search_order = ("kd-minimap2", "whippetmap", "minimap2")
    elif fam == "nucmer":
        search_order = ("kd-mummer4", "nucmer")
    else:
        search_order = ("unimap",)

    for nm in search_order:
        found = shutil.which(nm)
        if found:
            return found
        for cand in _sibling_kairyu_candidates((nm,)):
            if cand.is_file() and os.access(cand, os.X_OK):
                return str(cand)
    return requested


def supports_kairyu_memory_budget(aligner_path: str) -> bool:
    base = os.path.basename(aligner_path)
    return base in KAIRYU_BUDGET_MINIMAP2


def plan_memory_budget(
    budget_raw: str,
    aligner_path: str,
    requested_threads: int,
    existing_params: str,
    host: Optional[HostMemory] = None,
) -> MemoryBudgetPlan:
    h = host or collect_host_memory()
    budget_bytes = parse_memory_budget(budget_raw, h)
    budget_mib = max(64, budget_bytes // (1024 * 1024))

    # Bound worker threads cleanly for small unified-memory envelopes (assume ~256 MiB DP scratch per thread).
    max_threads_for_budget = max(1, int(budget_mib // 256))
    rec_threads = max(1, min(requested_threads, max_threads_for_budget))
    threads_capped = rec_threads < requested_threads

    tokens = shlex.split(existing_params) if existing_params.strip() else []
    has_I = any(t == "-I" or t.startswith("-I") for t in tokens)
    has_K = any(t == "-K" or t.startswith("-K") for t in tokens)
    has_mb = any(t == "--memory-budget" or t.startswith("--memory-budget=") for t in tokens)

    fam = aligner_family(aligner_path)
    extra: list[str] = []
    forward_mb = False
    if fam == "minimap2":
        if supports_kairyu_memory_budget(aligner_path) and not has_mb:
            extra.extend(["--memory-budget", f"{budget_mib}M"])
            forward_mb = True
        else:
            # Losslessly tune -I / -K for stock minimap2 without overriding explicit user flags
            if not has_I:
                idx_m = max(64, min(4096, budget_mib // 2))
                extra.extend(["-I", f"{idx_m}M"])
            if not has_K:
                batch_m = max(32, min(500, budget_mib // 8))
                extra.extend(["-K", f"{batch_m}M"])

    note = f"budget={budget_mib}M, threads={requested_threads}->{rec_threads}"
    if forward_mb:
        note += f", forwarded --memory-budget {budget_mib}M to {os.path.basename(aligner_path)}"
    elif extra:
        note += f", added {' '.join(extra)}"

    return MemoryBudgetPlan(
        raw=budget_raw,
        budget_bytes=budget_bytes,
        recommended_threads=rec_threads,
        threads_capped=threads_capped,
        forward_budget_flag=forward_mb,
        mm2_extra_flags=tuple(extra),
        scratch_note=note,
    )
