"""Diagnostics (--doctor [--json]) for kd-ragtag (SetterScaf)."""

from __future__ import annotations

import json
import sys
from typing import Any, Optional

from ._version import __codename__, __upstream_commit__, __upstream_version__, __version__
from .budget import (
    collect_host_memory,
    parse_memory_budget,
    resolve_aligner_executable,
    supports_kairyu_memory_budget,
)
from .utilities.rust_bridge import backend_info


def run_doctor(memory_budget: Optional[str] = None) -> dict[str, Any]:
    host = collect_host_memory()
    mm2_exec = resolve_aligner_executable("minimap2", prefer_kairyu=True)
    nuc_exec = resolve_aligner_executable("nucmer", prefer_kairyu=True)
    uni_exec = resolve_aligner_executable("unimap", prefer_kairyu=True)

    budget_bytes = 0
    if memory_budget:
        budget_bytes = parse_memory_budget(memory_budget, host)

    report: dict[str, Any] = {
        "tool": "kd-ragtag",
        "codename": __codename__,
        "version": __version__,
        "upstream_version": __upstream_version__,
        "upstream_commit": __upstream_commit__,
        "python": sys.version.split()[0],
        "os": host.os_name,
        "arch": host.arch,
        "cpu_cores": host.cpu_cores,
        "physical_ram_bytes": host.physical_ram_bytes,
        "cgroup_limit_bytes": host.cgroup_limit_bytes,
        "effective_ram_bytes": host.effective_ram_bytes,
        "backend": backend_info(),
        "aligners": {
            "minimap2_resolved": mm2_exec,
            "minimap2_kairyu_budget": supports_kairyu_memory_budget(mm2_exec),
            "nucmer_resolved": nuc_exec,
            "unimap_resolved": uni_exec,
        },
        "memory_budget_bytes": budget_bytes,
    }
    return report


def print_doctor(report: dict[str, Any], as_json: bool = False) -> None:
    if as_json:
        print(json.dumps(report, indent=2))
        return
    phys_gib = report["physical_ram_bytes"] / (1024.0**3)
    eff_gib = report["effective_ram_bytes"] / (1024.0**3)
    b = report["backend"]
    a = report["aligners"]
    print(f"kd-ragtag {report['version']} ({report['codename']}; upstream RagTag {report['upstream_version']})")
    print(f"  OS / Arch:         {report['os']} / {report['arch']} (Python {report['python']})")
    print(f"  CPU cores:         {report['cpu_cores']}")
    print(f"  Physical RAM:      {phys_gib:.2f} GiB (effective: {eff_gib:.2f} GiB)")
    print(f"  Data plane:        {b['active']} (rust_available={b['rust_available']}, abi3={b['abi3']}, libhts={b['libhts_linked']})")
    print(f"  Minimap2 aligner:  {a['minimap2_resolved']} (kairyu_budget={a['minimap2_kairyu_budget']})")
    print(f"  Nucmer aligner:    {a['nucmer_resolved']}")
    if report["memory_budget_bytes"]:
        print(f"  Memory budget:     {report['memory_budget_bytes'] / (1024.0**2):.2f} MiB")
