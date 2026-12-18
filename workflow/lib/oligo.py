from __future__ import annotations

from collections.abc import Mapping
import shlex
from typing import Any

VALID_OLIGO_MODES = frozenset(("contig", "fragment_span"))
VALID_OLIGO_STRAND_MODES = frozenset(("unstranded", "forward", "reverse"))
VALID_OLIGO_UMI_METHODS = frozenset(("directional", "unique"))
DEFAULT_OLIGO_UMI_REGEX = r"_(?P<umi>[ACGTN]+)$"


def oligo_counts_settings(config: Mapping[str, Any]) -> dict[str, Any]:
    raw = (config.get("modules") or {}).get("oligo_counts", {})
    return dict(raw) if isinstance(raw, Mapping) else {}


def oligo_counts_mode(config: Mapping[str, Any]) -> str:
    return str(oligo_counts_settings(config).get("mode") or "contig").strip().lower()


def oligo_counts_strand_mode(config: Mapping[str, Any]) -> str:
    return (
        str(oligo_counts_settings(config).get("strand_mode") or "unstranded")
        .strip()
        .lower()
    )


def oligo_umi_settings(config: Mapping[str, Any]) -> dict[str, Any]:
    umi = oligo_counts_settings(config).get("umi", {})
    return dict(umi) if isinstance(umi, Mapping) else {}


def oligo_umi_enabled(config: Mapping[str, Any]) -> bool:
    return bool(oligo_umi_settings(config).get("enabled", False))


def oligo_counts_targets(config: Mapping[str, Any], results_dir: str) -> list[str]:
    targets = [
        f"{results_dir}/counts/oligo_counts/construct_counts.tsv",
        f"{results_dir}/qc/oligo_counts/oligo_counts_summary.tsv",
    ]
    if oligo_umi_enabled(config):
        targets.append(f"{results_dir}/counts/oligo_counts/construct_read_counts.tsv")
    if oligo_counts_mode(config) == "fragment_span":
        targets.append(
            f"{results_dir}/counts/oligo_counts/fragment_span_counts.tsv.gz"
        )
    return targets


def render_oligo_sample_args(config: Mapping[str, Any], layout: str) -> str:
    cfg = oligo_counts_settings(config)
    mode = oligo_counts_mode(config)
    strand_mode = oligo_counts_strand_mode(config)
    min_mapq = int(cfg.get("min_mapq", 10) if cfg.get("min_mapq") not in (None, "") else 0)
    min_aligned = int(
        cfg.get("min_aligned_length", 20)
        if cfg.get("min_aligned_length") not in (None, "")
        else 1
    )

    parts = [
        "--layout",
        shlex.quote(layout),
        "--mode",
        shlex.quote(mode),
        "--strand-mode",
        shlex.quote(strand_mode),
        "--min-mapq",
        str(min_mapq),
        "--min-aligned-length",
        str(min_aligned),
    ]

    max_nm = cfg.get("max_edit_distance")
    if max_nm not in (None, ""):
        parts.extend(["--max-edit-distance", str(int(max_nm))])

    min_flen = cfg.get("min_fragment_length")
    if min_flen not in (None, ""):
        parts.extend(["--min-fragment-length", str(int(min_flen))])

    max_flen = cfg.get("max_fragment_length")
    if max_flen not in (None, ""):
        parts.extend(["--max-fragment-length", str(int(max_flen))])

    umi = oligo_umi_settings(config)
    if bool(umi.get("enabled", False)):
        method = str(umi.get("method") or "directional").strip().lower()
        edit_dist = int(
            umi.get("edit_distance", 1)
            if umi.get("edit_distance") not in (None, "")
            else 1
        )
        regex = str(umi.get("qname_regex") or DEFAULT_OLIGO_UMI_REGEX)
        parts.extend(
            [
                "--umi-enabled",
                "--umi-method",
                shlex.quote(method),
                "--umi-edit-distance",
                str(edit_dist),
                "--umi-regex",
                shlex.quote(regex),
            ]
        )
        if bool(umi.get("drop_n", True)):
            parts.append("--umi-drop-n")

    return " ".join(parts)
