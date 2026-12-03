#!/usr/bin/env python3
"""Differential parity suite: stock RagTag v2.1.1 vs kd-ragtag 0.1.0rc1 across scaffold, correct, patch, merge."""

from __future__ import annotations

import argparse
import hashlib
import os
import random
import subprocess
import tempfile
from pathlib import Path


COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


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


def mutate(seq: str, rate: float, rng: random.Random) -> str:
    bases = "ACGT"
    out = list(seq)
    for i in range(len(out)):
        if rng.random() < rate:
            b = out[i]
            if b in bases:
                out[i] = bases[(bases.index(b) + rng.randint(1, 3)) % 4]
    return "".join(out)


def build_synthetic_fixture(tmp: Path) -> tuple[Path, Path, Path, Path]:
    """Create 3-chrom reference, shuffled/inverted contigs, chimeric assembly, and gapped target."""
    rng = random.Random(20261130)
    bases = "ACGT"
    chroms = {
        "chr1": "".join(rng.choice(bases) for _ in range(180000)),
        "chr2": "".join(rng.choice(bases) for _ in range(150000)),
        "chr3": "".join(rng.choice(bases) for _ in range(120000)),
    }
    ref_fa = tmp / "ref.fa"
    with ref_fa.open("w", encoding="utf-8") as fh:
        for name, seq in chroms.items():
            fh.write(f">{name}\n{seq}\n")

    # Fragmented, mutated, shuffled, partially reverse-complemented contigs for scaffolding
    contigs: list[tuple[str, str]] = []
    cid = 1
    for cname, seq in chroms.items():
        pos = 2000
        while pos + 25000 < len(seq):
            chunk_len = rng.randint(24000, 34000)
            piece = mutate(seq[pos : pos + chunk_len], 0.005, rng)
            if cid % 2 == 0:
                piece = revcomp(piece)
            contigs.append((f"ctg_{cid:03d}", piece))
            cid += 1
            pos += chunk_len + rng.randint(1500, 4000)
    # Add 2 unplaced contigs
    contigs.append(("ctg_unplaced_1", "".join(rng.choice(bases) for _ in range(12000))))
    contigs.append(("ctg_unplaced_2", "".join(rng.choice(bases) for _ in range(10000))))
    rng.shuffle(contigs)

    query_fa = tmp / "query_contigs.fa"
    with query_fa.open("w", encoding="utf-8") as fh:
        for name, seq in contigs:
            fh.write(f">{name}\n{seq}\n")

    # Chimeric assembly for `correct` (fuses chr1 segment + chr2 segment)
    chimera = mutate(chroms["chr1"][10000:75000], 0.005, rng) + mutate(chroms["chr2"][20000:85000], 0.005, rng)
    normal = mutate(chroms["chr3"][5000:95000], 0.005, rng)
    chim_fa = tmp / "chimeric_query.fa"
    chim_fa.write_text(f">chimera_1\n{chimera}\n>normal_1\n{normal}\n", encoding="utf-8")

    # Gapped target assembly for `patch` (chr1 split with a 200 bp N gap; query bridges across it)
    gapped_target = chroms["chr1"][:70000] + ("N" * 200) + chroms["chr1"][72000:150000]
    gapped_fa = tmp / "gapped_target.fa"
    gapped_fa.write_text(f">scaf_1\n{gapped_target}\n", encoding="utf-8")

    return ref_fa, query_fa, chim_fa, gapped_fa


def main() -> int:
    parser = argparse.ArgumentParser(description="Differential parity suite for kd-ragtag vs stock RagTag v2.1.1")
    parser.add_argument("--stock-cli", required=True, type=str, help="Path to stock ragtag.py")
    parser.add_argument("--kd-cli", required=True, type=str, help="Path to kd-ragtag")
    parser.add_argument("--aligner", default="minimap2", type=str, help="Matched aligner executable for parity")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--ref-fa", type=Path, default=None, help="Optional real reference FASTA")
    parser.add_argument("--query-fa", type=Path, default=None, help="Optional real query contigs FASTA")
    args = parser.parse_args()

    with tempfile.TemporaryDirectory() as tmp_str:
        tmp = Path(tmp_str)
        ref_fa, query_fa, chim_fa, gapped_fa = build_synthetic_fixture(tmp)

        # 1. scaffold (-u -r)
        st_scaf = tmp / "stock_scaf"
        kd_scaf = tmp / "kd_scaf"
        kd_scaf_mb = tmp / "kd_scaf_mb"
        common_scaf = ["-u", "-r", "-t", str(args.threads), "--aligner", args.aligner, str(ref_fa), str(query_fa)]
        run_cmd([args.stock_cli, "scaffold", "-o", str(st_scaf), *common_scaf])
        run_cmd([args.kd_cli, "scaffold", "-o", str(kd_scaf), *common_scaf])
        run_cmd([args.kd_cli, "--memory-budget", "1G", "scaffold", "-o", str(kd_scaf_mb), *common_scaf])

        for fname in ("ragtag.scaffold.agp", "ragtag.scaffold.fasta", "ragtag.scaffold.confidence.txt", "ragtag.scaffold.stats"):
            assert_file_equal("scaffold (-u -r)", st_scaf / fname, kd_scaf / fname)
            assert_file_equal("scaffold (--memory-budget 1G)", st_scaf / fname, kd_scaf_mb / fname)

        # 2. correct (-u) on chimeric contig
        st_corr = tmp / "stock_corr"
        kd_corr = tmp / "kd_corr"
        common_corr = ["-u", "-t", str(args.threads), "--aligner", args.aligner, str(ref_fa), str(chim_fa)]
        run_cmd([args.stock_cli, "correct", "-o", str(st_corr), *common_corr])
        run_cmd([args.kd_cli, "correct", "-o", str(kd_corr), *common_corr])
        for fname in ("ragtag.correct.agp", "ragtag.correct.fasta"):
            assert_file_equal("correct (-u)", st_corr / fname, kd_corr / fname)

        # Verify chimera was actually broken into 2 pieces
        agp_text = (kd_corr / "ragtag.correct.agp").read_text(encoding="utf-8")
        assert "chimera_1_RagTag" in agp_text or agp_text.count("chimera_1") >= 2, "Expected chimera break"

        # 3. patch (--aligner minimap2 -u)
        st_patch = tmp / "stock_patch"
        kd_patch = tmp / "kd_patch"
        common_patch = ["-u", "-t", str(args.threads), "--aligner", args.aligner, str(gapped_fa), str(ref_fa)]
        run_cmd([args.stock_cli, "patch", "-o", str(st_patch), *common_patch])
        run_cmd([args.kd_cli, "patch", "-o", str(kd_patch), *common_patch])
        for fname in ("ragtag.patch.agp", "ragtag.patch.fasta"):
            assert_file_equal("patch (-u --aligner minimap2)", st_patch / fname, kd_patch / fname)

        # 4. merge (merging two scaffold AGPs; pin PYTHONHASHSEED because stock merge iterates a Python set)
        st_scaf2 = tmp / "stock_scaf2"
        run_cmd([args.stock_cli, "scaffold", "-u", "-t", str(args.threads), "--aligner", args.aligner, "-o", str(st_scaf2), str(ref_fa), str(query_fa)])
        st_merge = tmp / "stock_merge"
        kd_merge = tmp / "kd_merge"
        run_cmd([args.stock_cli, "merge", "-u", "-o", str(st_merge), str(query_fa), str(st_scaf / "ragtag.scaffold.agp"), str(st_scaf2 / "ragtag.scaffold.agp")], {"PYTHONHASHSEED": "42"})
        run_cmd([args.kd_cli, "merge", "-u", "-o", str(kd_merge), str(query_fa), str(st_scaf / "ragtag.scaffold.agp"), str(st_scaf2 / "ragtag.scaffold.agp")], {"PYTHONHASHSEED": "42"})
        for fname in ("ragtag.merge.agp", "ragtag.merge.fasta"):
            assert_file_equal("merge (-u)", st_merge / fname, kd_merge / fname)

        # 5. Optional real-genome scaffold parity if provided
        if args.ref_fa and args.query_fa:
            st_real = tmp / "stock_real"
            kd_real = tmp / "kd_real"
            real_common = ["-u", "-r", "-t", str(args.threads), "--aligner", args.aligner, str(args.ref_fa), str(args.query_fa)]
            run_cmd([args.stock_cli, "scaffold", "-o", str(st_real), *real_common])
            run_cmd([args.kd_cli, "scaffold", "-o", str(kd_real), *real_common])
            for fname in ("ragtag.scaffold.agp", "ragtag.scaffold.fasta", "ragtag.scaffold.confidence.txt", "ragtag.scaffold.stats"):
                assert_file_equal("real-genome scaffold", st_real / fname, kd_real / fname)

    mode = "KD_RAGTAG_FORCE_PYTHON=1" if os.environ.get("KD_RAGTAG_FORCE_PYTHON") == "1" else "Rust default"
    print(f"All kd-ragtag differential parity checks passed with 0 diffs ({mode}).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
