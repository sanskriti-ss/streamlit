"""Build and verify a BacDive dashboard data release."""

import argparse
import gzip
import hashlib
import json
import shutil
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from bacdive_release.aggregates import generate_aggregates
from bacdive_release.observations import normalize
from fungi_investigation.fung_growth_ingest import ingest_fung_growth

MANIFEST = "bacdive-data-manifest.json"
FUNGAL_INPUTS = {
    "raw/fung_growth/sample_export.csv": "test fixture",
    "metabolite_aliases.csv": "local alias rules",
    "metabolite_bridges.csv": "local inference rules",
    "predicted/fungi_phenotype_confidence.csv": "imported antiSMASH prediction snapshot",
    "predicted/fungi_utilization_confidence.csv": "imported protein annotation prediction snapshot",
}


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def compress(source, destination):
    with source.open("rb") as original, destination.open("wb") as target:
        with gzip.GzipFile(filename="", mode="wb", fileobj=target, mtime=0) as archive:
            shutil.copyfileobj(original, archive)


def stage_fungi(source, fungi):
    for relative in FUNGAL_INPUTS:
        target = fungi / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source / relative, target)
    experimental = ingest_fung_growth(
        fungi / "raw/fung_growth/sample_export.csv",
        aliases_path=fungi / "metabolite_aliases.csv",
    )
    (fungi / "experimental").mkdir()
    experimental.to_csv(fungi / "experimental/fungi_phenotypes_long.csv", index=False)
    return len(experimental)


def build(args):
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    if any(output.iterdir()):
        raise ValueError("Build output must be a new or empty directory")

    with TemporaryDirectory(dir=output.parent) as temporary:
        work = Path(temporary)
        normalized = work / "normalized"
        coverage = normalize(args.raw, args.selection, normalized)
        counts = generate_aggregates(normalized, work)
        for name in ("records.csv", "observations.csv"):
            compress(normalized / name, work / f"bacdive-{name}.gz")
        shutil.rmtree(normalized)

        experimental_rows = stage_fungi(args.fungi, work / "fungi_data")

        files = sorted(path for path in work.rglob("*") if path.is_file())
        artifacts = {
            path.relative_to(work).as_posix(): {"sha256": sha256(path), "bytes": path.stat().st_size}
            for path in files
        }
        manifest = {
            "schema_version": 1,
            "release": args.release,
            "snapshot": args.snapshot,
            "citation": "Schober et al., BacDive in 2025, https://doi.org/10.1093/nar/gkae959",
            "license": "CC BY 4.0 for BacDive-derived data",
            "source_inputs": {
                "raw_phenotype_export": {"name": args.raw.name, "sha256": sha256(args.raw)},
                "advanced_search_selection": {
                    "name": args.selection.name,
                    "sha256": sha256(args.selection),
                    "notes": args.selection_notes,
                },
            },
            "fungal_inputs": FUNGAL_INPUTS,
            "fungal_experimental": {"kind": "test fixture", "rows": experimental_rows},
            "tools": {"python": sys.version.split()[0], "pandas": pd.__version__, "numpy": np.__version__},
            "coverage": coverage,
            "counts": counts,
            "artifacts": artifacts,
        }
        (work / MANIFEST).write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        verify(work)
        for path in work.iterdir():
            path.rename(output / path.name)
    print(f"Built {args.release} with {counts['records']:,} BacDive records in {output}")


def verify(output):
    manifest = json.loads((output / MANIFEST).read_text(encoding="utf-8"))
    for relative, expected in manifest["artifacts"].items():
        path = output / relative
        if sha256(path) != expected["sha256"] or path.stat().st_size != expected["bytes"]:
            raise ValueError(f"Artifact mismatch: {relative}")
    print(f"Verified {len(manifest['artifacts'])} artifacts for {manifest['release']}")


def reproduce(output):
    verify(output)
    manifest_path = output / MANIFEST
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    with TemporaryDirectory() as temporary:
        work = Path(temporary)
        normalized = work / "normalized"
        normalized.mkdir()
        for name in ("records.csv", "observations.csv"):
            with gzip.open(output / f"bacdive-{name}.gz", "rb") as original:
                with (normalized / name).open("wb") as destination:
                    shutil.copyfileobj(original, destination)
        counts = generate_aggregates(normalized, work)
        if counts != manifest["counts"]:
            raise ValueError("Reproduced counts differ from the release manifest")
        stage_fungi(output / "fungi_data", work / "fungi_data")
        recreated = 0
        for relative, expected in manifest["artifacts"].items():
            path = work / relative
            if relative.startswith("bacdive-"):
                continue  # The canonical archives were verified as reproduction inputs.
            if sha256(path) != expected["sha256"]:
                raise ValueError(f"Reproduced artifact differs: {relative}")
            recreated += 1
    print(f"Reproduced {recreated} dashboard artifacts for {manifest['release']}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    builder = commands.add_parser("build")
    for name in ("raw", "selection", "fungi", "output"):
        builder.add_argument(f"--{name}", type=Path, required=True)
    for name in ("release", "snapshot", "selection-notes"):
        builder.add_argument(f"--{name}", required=True)
    checker = commands.add_parser("verify")
    checker.add_argument("--output", type=Path, default=Path.cwd())
    reproducer = commands.add_parser("reproduce")
    reproducer.add_argument("--output", type=Path, default=Path.cwd())
    args = parser.parse_args()
    if args.command == "build":
        build(args)
    elif args.command == "reproduce":
        reproduce(args.output)
    else:
        verify(args.output)


if __name__ == "__main__":
    main()
