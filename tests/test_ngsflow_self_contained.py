from __future__ import annotations

from copy import deepcopy
import importlib.util
import os
from pathlib import Path
import shutil
import subprocess
import sys

import yaml

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "workflow" / "lib") not in sys.path:
    sys.path.insert(0, str(ROOT / "workflow" / "lib"))

from config import resolve_config as lib_resolve_config  # noqa: E402
from samples import input_stage as lib_input_stage  # noqa: E402
from samples import load_samples as lib_load_samples  # noqa: E402
from validation import validate_resolved_config as lib_validate  # noqa: E402


def _load_ngsflow():
    spec = importlib.util.spec_from_file_location(
        "ngsflow", ROOT / "config" / "bin" / "ngsflow.py"
    )
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_ngsflow_self_contained_in_snakedeploy_workspace_without_workflow_dir(
    tmp_path: Path,
):
    """Simulate a `snakedeploy deploy-workflow` workspace containing ONLY `config/` (no `workflow/`)
    and empty PYTHONPATH, verifying `ngsflow.py` runs `init-run`, `explain`, and `validate` cleanly.
    """
    ws = tmp_path / "snakedeploy_ws"
    shutil.copytree(ROOT / "config", ws / "config")
    assert not (ws / "workflow").exists()

    clean_env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    py_exe = "/home/isaac/miniforge3/envs/snakeverse-dev/bin/python"
    if not Path(py_exe).exists():
        py_exe = sys.executable

    def run_nf(*nf_args: str, check: bool = True) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [py_exe, "config/bin/ngsflow.py", *nf_args],
            cwd=str(ws),
            env=clean_env,
            capture_output=True,
            text=True,
            check=check,
        )

    assert "nrseq" in run_nf("list", "assays").stdout

    for assay, recipe, run_name in (
        ("generic", "fastq_to_bam", "sd_generic"),
        ("rnaseq", "star_featurecounts", "sd_rnaseq"),
        ("atacseq", "encode4_bowtie2_macs3", "sd_atac"),
        ("eclip", "encode_eclip", "sd_eclip"),
        ("mutational_profiling", "hypertribe", "sd_mutprof"),
        ("nrseq", "timelapse_star", "sd_nrseq"),
        ("nrseq", "from_bam", "sd_nrseq_bam"),
    ):
        run_nf(
            "init-run",
            "--assay",
            assay,
            "--recipe",
            recipe,
            "--genome",
            "hg38",
            "--run-name",
            run_name,
            "--overwrite",
        )
        run_nf("explain")
        # Blank reference FASTA/GTF in freshly initialized config must fail with validation error, NEVER ImportError/FileNotFoundError on workflow/lib!
        res = run_nf("validate", check=False)
        assert "ImportError" not in res.stderr
        assert "ModuleNotFoundError" not in res.stderr
        assert "workflow/lib" not in res.stderr

    # Populate valid references & SRA sample sheet for `sd_rnaseq` and verify `validate` succeeds (exit 0)!
    run_nf("activate-run", "sd_rnaseq")
    fa = ws / "genome.fa"
    gtf = ws / "genes.gtf"
    fa.write_text(">chr1\nACGT\n", encoding="utf-8")
    gtf.write_text('chr1\tref\texon\t1\t4\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n', encoding="utf-8")

    ref_p = ws / "config/references/hg38.yaml"
    ref_doc = yaml.safe_load(ref_p.read_text(encoding="utf-8"))
    ref_doc["reference"]["fasta"] = str(fa)
    ref_doc["reference"]["gtf"] = str(gtf)
    ref_p.write_text(yaml.safe_dump(ref_doc, sort_keys=False), encoding="utf-8")

    (ws / "config/samples/sd_rnaseq.tsv").write_text(
        "sample_id\tunit_id\tfastq_1\tfastq_2\tcondition\treplicate\tstrandedness\tsra_id\tsra_layout\n"
        "WT_1\tL001\t\t\tWT\t1\treverse\tSRR32329130\tpaired\n"
        "SMG1i_1\tL001\t\t\tSMG1i\t1\treverse\tSRR32329126\tpaired\n",
        encoding="utf-8",
    )

    ok = run_nf("validate")
    assert "Valid SnakeVerse configuration: config/runs/sd_rnaseq.yaml" in ok.stdout


def test_ngsflow_standalone_validation_matches_workflow_lib_across_all_test_configs():
    """Ensure self-contained `ngsflow.py` validation produces identical errors & warnings to `workflow/lib/validation.py`."""
    nf = _load_ngsflow()
    cfg_files = sorted((ROOT / ".test" / "configs").glob("*.yaml"))
    assert len(cfg_files) >= 12

    for cfg_path in cfg_files:
        rel_cfg = cfg_path.relative_to(ROOT).as_posix()
        nf_cfg = nf.resolve_config(rel_cfg)
        nf_samples = nf._load_validated_samples(nf_cfg)
        nf_errs, nf_warns = nf.validate_resolved_config(nf_cfg, nf_samples)

        lib_cfg = lib_resolve_config(cfg_path)
        # Note: `.test/configs/*.yaml` point to `.test/configs/tools/` via `pointer_path.parent`, ensure identical tools dict
        lib_cfg["tools"] = deepcopy(nf_cfg["tools"])
        lib_samples = lib_load_samples(
            str(lib_cfg["samples"]),
            str(lib_cfg["assay"]),
            ROOT,
            lib_input_stage(lib_cfg),
        )
        lib_errs, lib_warns = lib_validate(lib_cfg, lib_samples)
        assert nf_errs == lib_errs, f"Mismatch in errors for {rel_cfg}"
        assert nf_warns == lib_warns, f"Mismatch in warnings for {rel_cfg}"

        # Also test mutated broken configs for parity
        broken_nf = deepcopy(nf_cfg)
        broken_lib = deepcopy(lib_cfg)
        broken_nf["reference"]["fasta"] = ""
        broken_lib["reference"]["fasta"] = ""
        broken_nf["tools"].pop("samtools", None)
        broken_lib["tools"].pop("samtools", None)
        assert nf.validate_resolved_config(broken_nf, nf_samples) == lib_validate(
            broken_lib, lib_samples
        )
