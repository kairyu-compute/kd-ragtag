"""Unified in-process CLI entrypoint for kd-ragtag (SetterScaf)."""

from __future__ import annotations

import importlib
import sys
from typing import Optional

from ._version import __codename__, __upstream_version__, __version__
from .budget import parse_memory_budget
from .doctor import print_doctor, run_doctor

CITATION = """
Alonge, Michael, et al. "Automated assembly scaffolding elevates a new tomato system for high-throughput genome editing."
Genome Biology (2022).
https://doi.org/10.1186/s13059-022-02823-7

** RagTag supersedes RaGOO **

Alonge, Michael, et al. "RaGOO: fast and accurate reference-guided scaffolding of draft genomes."
Genome Biology 20.1 (2019): 1-17.
https://doi.org/10.1186/s13059-019-1829-6
"""

SUBCOMMANDS = {
    "correct": "kd_ragtag.scripts.correct",
    "scaffold": "kd_ragtag.scripts.scaffold",
    "patch": "kd_ragtag.scripts.patch",
    "merge": "kd_ragtag.scripts.merge",
    "agp2fa": "kd_ragtag.scripts.agp2fa",
    "agpcheck": "kd_ragtag.scripts.agpcheck",
    "asmstats": "kd_ragtag.scripts.asmstats",
    "splitasm": "kd_ragtag.scripts.splitasm",
    "delta2paf": "kd_ragtag.scripts.delta2paf",
    "paf2delta": "kd_ragtag.scripts.paf2delta",
    "updategff": "kd_ragtag.scripts.update_gff",
    "stats": "kd_ragtag.scripts.stats",
    "rename": "kd_ragtag.scripts.rename",
    "break_query": "kd_ragtag.scripts.break_query",
    "create_links": "kd_ragtag.scripts.create_links",
}

BUDGET_SUBCOMMANDS = {"scaffold", "correct", "patch", "merge"}


def _usage_text() -> str:
    return (
        f"kd-ragtag ({__codename__}): Kairyu-DNA reference-guided scaffolding and assembly improvement.\n"
        f"Version: {__version__} (upstream RagTag {__upstream_version__})\n\n"
        "usage: kd-ragtag [--memory-budget SIZE] <command> [options]\n"
        "       kd-ragtag --doctor [--json] [--memory-budget SIZE]\n\n"
        "    assembly improvement:\n"
        "      correct         homology-based misassembly correction\n"
        "      scaffold        homology-based assembly scaffolding\n"
        "      patch           homology-based assembly patching\n"
        "      merge           scaffold merging\n\n"
        "    file utilities:\n"
        "      agp2fa          build a FASTA file from an AGP file\n"
        "      agpcheck        check for valid AGP file format\n"
        "      asmstats        assembly statistics\n"
        "      splitasm        split an assembly at gaps\n"
        "      delta2paf       delta to PAF file conversion\n"
        "      paf2delta       PAF to delta file conversion\n"
        "      updategff       update gff intervals\n\n"
        "    options:\n"
        "      --doctor [--json]       inspect host architecture, RAM, Rust backend, and aligners\n"
        "      --memory-budget SIZE    advisory RAM budget forwarded to Kairyu aligners\n"
        "      -c, --citation\n"
        "      -v, --version\n"
    )


def _validate_memory_budget_args(args: list[str]) -> None:
    i = 0
    while i < len(args):
        tok = args[i]
        if tok == "--memory-budget":
            if i + 1 >= len(args):
                raise ValueError("--memory-budget requires a SIZE argument (e.g. 512M, 2G, auto)")
            parse_memory_budget(args[i + 1])
            i += 2
            continue
        if tok.startswith("--memory-budget="):
            parse_memory_budget(tok.split("=", 1)[1])
        i += 1


def main(argv: Optional[list[str]] = None) -> int:
    raw_args = list(sys.argv[1:] if argv is None else argv)
    if not raw_args:
        print(_usage_text())
        return 0

    try:
        _validate_memory_budget_args(raw_args)
    except ValueError as exc:
        sys.stderr.write(f"kd-ragtag: error: {exc}\n")
        return 2

    # Parse top-level flags appearing before the subcommand
    top_budget: Optional[str] = None
    doctor_mode = False
    doctor_json = False
    idx = 0
    while idx < len(raw_args):
        tok = raw_args[idx]
        if tok in {"-h", "--help"} and idx == 0:
            print(_usage_text())
            return 0
        if tok in {"-v", "--version"} and idx == 0:
            print(f"kd-ragtag {__version__} ({__codename__}; upstream RagTag {__upstream_version__})")
            return 0
        if tok in {"-c", "--citation"} and idx == 0:
            print(CITATION)
            return 0
        if tok == "--doctor":
            doctor_mode = True
            idx += 1
            continue
        if tok == "--json":
            doctor_json = True
            idx += 1
            continue
        if tok == "--memory-budget":
            if idx + 1 >= len(raw_args):
                sys.stderr.write("error: --memory-budget requires a SIZE argument\n")
                return 2
            top_budget = raw_args[idx + 1]
            idx += 2
            continue
        if tok.startswith("--memory-budget="):
            top_budget = tok.split("=", 1)[1]
            idx += 1
            continue
        break

    if doctor_mode:
        report = run_doctor(memory_budget=top_budget)
        print_doctor(report, as_json=doctor_json)
        return 0

    if idx >= len(raw_args):
        print(_usage_text())
        return 0

    cmd = raw_args[idx]
    sub_args = raw_args[idx + 1 :]

    if cmd not in SUBCOMMANDS:
        print(_usage_text())
        print(f"\n** unrecognized command: {cmd} **")
        return 2

    if top_budget and cmd in BUDGET_SUBCOMMANDS and "--memory-budget" not in sub_args and not any(
        a.startswith("--memory-budget=") for a in sub_args
    ):
        sub_args = ["--memory-budget", top_budget, *sub_args]

    mod = importlib.import_module(SUBCOMMANDS[cmd])
    saved_argv = sys.argv
    try:
        sys.argv = [f"kd-ragtag {cmd}", *sub_args]
        mod.main()
    finally:
        sys.argv = saved_argv
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
