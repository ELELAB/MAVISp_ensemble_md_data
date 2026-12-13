#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Import Mol_An time series into the MAVISp ensemble data tree."""

import argparse
from collections import defaultdict
import filecmp
import os
from pathlib import Path
import re
import shutil
import tempfile

from construct_names import normalize_construct, parse_construct

DEFAULT_SOURCE = Path("/data/raw_data/computational_data/simulations_data")
DEFAULT_SATURATION = DEFAULT_SOURCE.with_name("mavisp_data_saturation")
FILES = {
    "min_pbc_dist_merged.xvg": "mindist",
    "r_gyrate.xvg": "rg_ca",
    "rmsd.xvg": "rmsd_mainchain",
}
ALTERNATES = {
    "min_pbc_dist_merged.xvg": "min_pbc_dist.xvg",
    "rmsd.xvg": "rmsd_Protein.xvg",
}

VARIANT_SUFFIX = re.compile(r"_[ACDEFGHIKLMNPQRSTVWY][1-9][0-9]*[ACDEFGHIKLMNPQRSTVWY]$")


def copy_new(source, destination):
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=destination.parent) as staged:
        shutil.copyfile(source, staged.name)
        os.chmod(staged.name, source.stat().st_mode & 0o666)
        # Publish only a complete file and fail if another importer got there first.
        os.link(staged.name, destination)


def ensemble_genes(root):
    genes = {}
    for entry in sorted(root.iterdir()):
        if entry.name.startswith(".") or not (entry / "ensemble_mode").is_dir():
            continue
        key = entry.name.casefold()
        if key in genes:
            raise ValueError(f"Ambiguous ensemble entry names: {genes[key]} and {entry.name}")
        genes[key] = entry.name
    return genes


def simulation_folders(source, genes, project_filter):
    for project in sorted(source.iterdir()):
        if project.name.startswith(".") or not project.is_dir():
            continue
        if project_filter is not None and project.name != project_filter:
            continue
        for gene in sorted(project.iterdir()):
            if gene.name.startswith(".") or gene.name.casefold() not in genes or not gene.is_dir():
                continue
            yield from sorted(gene.glob("*/*/replicate*/*/md"))


def curated_constructs(saturation, gene):
    stability = saturation / gene / "ensemble_mode" / "stability"
    constructs = set()
    for replicate in sorted(stability.glob("md_rep*")):
        if not replicate.is_dir() or not re.fullmatch(r"md_rep[1-9][0-9]*(?:_25)?", replicate.name):
            continue
        for folder in sorted(replicate.iterdir()):
            if not folder.is_dir() or folder.name.startswith("."):
                continue
            try:
                constructs.add(normalize_construct(folder.name))
            except ValueError as error:
                print(f"WARNING unable to read curated construct {folder}: {error}")
    return constructs


def audit_constructs(runs, saturation):
    observed = defaultdict(lambda: defaultdict(set))
    for (gene, construct, _), folders in runs.items():
        observed[gene][construct].update(folder.parent.parents[2] for folder in folders)

    print("\nProteins with multiple raw constructs")
    multiple = 0
    for gene, constructs in sorted(observed.items()):
        if len(constructs) > 1:
            print(f"{gene}: {', '.join(sorted(constructs))}")
            multiple += 1
    print(f"{multiple} proteins with multiple raw constructs")

    print("\nRaw constructs without an exact curated match")
    findings = 0
    for gene, constructs in sorted(observed.items()):
        curated = curated_constructs(saturation, gene)
        curated_ranges = {tuple(parse_construct(name)[1]) for name in curated}
        for name, paths in sorted(constructs.items()):
            if name in curated:
                continue
            if not curated:
                status = "NO CURATED MD RANGE"
            elif tuple(parse_construct(name)[1]) in curated_ranges:
                status = "SAME RANGE, DIFFERENT SOURCE"
            else:
                status = "RANGE MISMATCH"
            print(f"{status} {gene}: {name} | curated: {', '.join(sorted(curated)) or 'unavailable'}")
            for path in sorted(paths):
                print(f"  {path}")
            findings += 1
    print(f"{len(observed)} proteins scanned; {findings} raw constructs without an exact curated match")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", nargs="?", type=Path, help="Root of mavisp_ensemble_md_data")
    parser.add_argument("--source", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--saturation", type=Path, default=DEFAULT_SATURATION,
                        help="MAVISp data root used to select ensemble-mode entries")
    for field in ("project", "gene", "state", "construct", "force-field"):
        parser.add_argument(f"--{field}", help=f"Only import this {field.replace('-', ' ')}")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--apply", action="store_true", help="Copy files after checking all matching runs")
    mode.add_argument("--audit-constructs", action="store_true",
                      help="Report raw and curated MD construct differences without copying files")
    args = parser.parse_args()
    if args.destination is None and not args.audit_constructs:
        parser.error("destination is required for importing")
    if not args.source.is_dir():
        parser.error(f"Source directory is unavailable: {args.source}")

    if not args.saturation.is_dir():
        parser.error(f"MAVISp data directory is unavailable: {args.saturation}")
    try:
        genes = ensemble_genes(args.saturation)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    if not genes:
        parser.error(f"No ensemble-mode entries found in {args.saturation}")
    if args.gene:
        key = args.gene.casefold()
        if key not in genes:
            parser.error(f"{args.gene!r} is not an ensemble-mode entry in {args.saturation}")
        genes = {key: genes[key]}
    print(f"Scanning for {len(genes)} MAVISp ensemble-mode entries from {args.saturation}")

    runs = {}
    skipped = variants = errors = 0
    for folder in simulation_folders(args.source, genes, args.project):
        if not folder.is_dir():
            continue
        _, gene, state, construct, replicate, force_field, _ = folder.relative_to(args.source).parts
        match = re.fullmatch(r"replicate([1-9][0-9]*)", replicate)
        if not match or any(part.startswith(".") for part in (state, construct, force_field)):
            continue
        filters = ((args.state, state), (args.construct, construct), (args.force_field, force_field))
        if any(requested is not None and requested != actual for requested, actual in filters):
            continue
        if VARIANT_SUFFIX.search(construct):
            print(f"SKIP variant construct {construct}: {folder}")
            variants += 1
            continue
        if not any(path.is_file() for path in folder.glob("*.xtc")):
            print(f"SKIP no trajectory (.xtc) in md directory: {folder}")
            skipped += 1
            continue
        try:
            construct_id = normalize_construct(construct)
        except ValueError as error:
            print(f"ERROR {folder}: {error}")
            errors += 1
            continue
        key = (genes[gene.casefold()], construct_id, f"md_rep{match[1]}")
        runs.setdefault(key, []).append(folder / "Mol_An")

    if args.audit_constructs:
        audit_constructs(runs, args.saturation)
        if errors:
            parser.exit(1, f"Audit incomplete: {errors} raw runs had invalid construct names.\n")
        return

    if not runs and not errors:
        if skipped or variants:
            print(f"No eligible runs to import. Skipped {skipped} md directories without XTC files "
                  f"and {variants} variant runs.")
            return
        parser.exit(1, "No matching md directories found.\n")

    copies = []
    unchanged = 0
    for (gene, construct, replicate), folders in sorted(runs.items()):
        target = args.destination / gene / construct / replicate / "timeseries"
        if len(folders) != 1:
            print(f"ERROR {target}: multiple source runs")
            for folder in folders:
                print(f"  {folder}")
            errors += 1
            continue
        folder, = folders
        if not folder.is_dir():
            print(f"ERROR missing Mol_An directory: {folder}")
            errors += 1
            continue
        for filename, module in FILES.items():
            source = folder / filename
            alternate = folder / ALTERNATES[filename] if filename in ALTERNATES else None
            if (not source.is_file() or source.stat().st_size == 0) and alternate is not None:
                source = alternate
            destination = target / module / filename
            if not source.is_file() or source.stat().st_size == 0:
                expected = f"{folder / filename} or {alternate}" if alternate else str(source)
                print(f"ERROR missing or empty required XVG: {expected}")
                errors += 1
                continue
            if destination.exists() or destination.is_symlink():
                if destination.is_file() and filecmp.cmp(source, destination, shallow=False):
                    unchanged += 1
                    continue
                print(f"ERROR destination already exists with different content: {destination}")
                print(f"  Source: {source}")
                errors += 1
                continue
            copies.append((source, destination))
            print(f"{'PLAN' if args.apply else 'WOULD COPY'} {source} -> {destination}")

    print(f"{len({gene for gene, _, _ in runs})} genes, {len(runs)} gene/construct/replicate groups "
          f"· {len(copies)} to copy · {unchanged} unchanged · {skipped} skipped without XTC · {variants} variant runs skipped · {errors} errors")
    if errors:
        parser.exit(1, "Import blocked before copying. Resolve the errors and rerun.\n")
    if args.apply:
        for source, destination in copies:
            try:
                copy_new(source, destination)
            except OSError as error:
                parser.exit(1, f"Could not copy {source} to {destination}: {error}\n")
        print(f"Copied {len(copies)} files.")


if __name__ == "__main__":
    main()
