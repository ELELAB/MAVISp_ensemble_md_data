#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Import Mol_An time series into the MAVISp ensemble data tree."""

import argparse
from collections import defaultdict
import csv
import filecmp
from itertools import groupby
import os
from pathlib import Path
import re
import shutil
import tempfile

from construct_names import COFACTOR_CODES, normalize_construct, parse_construct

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


MD_RUN_NAME = re.compile(r"md(?:_rep[1-9][0-9]*)?(?:_25)?")


def stability_ranges(ensemble):
    stability = ensemble / "stability"
    ranges = set()
    for replicate in sorted(stability.glob("md*")):
        if not replicate.is_dir() or not MD_RUN_NAME.fullmatch(replicate.name):
            continue
        for folder in sorted(replicate.iterdir()):
            if not folder.is_dir() or folder.name.startswith("."):
                continue
            try:
                ranges.add(tuple(parse_construct(folder.name)[1]))
            except ValueError as error:
                print(f"WARNING unable to read curated construct {folder}: {error}")
    return ranges


def accessibility_ranges(paths):
    ranges = set()
    for path in sorted(paths):
        if path.parent.name.startswith("."):
            continue
        try:
            with path.open(newline="") as stream:
                residues = sorted({int(row["residue"]) for row in csv.DictReader(stream)})
            if not residues or residues[0] < 1:
                raise ValueError("expected positive residue numbers")
        except (OSError, KeyError, TypeError, ValueError) as error:
            print(f"WARNING unable to read curated residue coverage {path}: {error}")
            continue
        intervals = []
        for _, group in groupby(enumerate(residues), key=lambda item: item[1] - item[0]):
            positions = [position for _, position in group]
            intervals.append(f"{positions[0]}-{positions[-1]}")
        ranges.add(tuple(intervals))
    return ranges


def interaction_ranges(ensemble):
    return accessibility_ranges((ensemble / "local_interactions").glob("*/acc_REL.csv"))


def sasa_ranges(ensemble):
    return accessibility_ranges(path for path in (ensemble / "sas").glob("md*/acc_REL.csv")
                                if MD_RUN_NAME.fullmatch(path.parent.name))


WAIVABLE_ISSUES = {"range_mismatch", "no_curated_range"}
EXCEPTION_FIELDS = ("gene", "state", "construct", "issue", "reason")


def read_exceptions(path):
    if path is None:
        return {}
    exceptions = {}
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if tuple(reader.fieldnames or ()) != EXCEPTION_FIELDS:
            raise ValueError(f"{path}: expected tab-separated columns {', '.join(EXCEPTION_FIELDS)}")
        for row in reader:
            if None in row or not all(row[field] and row[field].strip() for field in EXCEPTION_FIELDS):
                raise ValueError(f"{path}:{reader.line_num}: all five fields are required")
            gene, state, construct, issue, reason = (row[field].strip() for field in EXCEPTION_FIELDS)
            if issue not in WAIVABLE_ISSUES:
                raise ValueError(f"{path}:{reader.line_num}: {issue!r} cannot be waived")
            key = (gene.casefold(), state, normalize_construct(construct), issue)
            if key in exceptions:
                raise ValueError(f"{path}:{reader.line_num}: duplicate exception")
            exceptions[key] = reason
    return exceptions


# Cofactor codes from MAVISp, plus the NAD/FAD aliases used by
# MAVISp_automatization's COFACTOR_METADATA_MAP.
STATE_COFACTORS = frozenset(code.casefold() for code in COFACTOR_CODES) | {"nad", "fad"}


def is_cofactor_state(state):
    """Accept any nonempty cofactor sequence, optionally ending in _bound."""
    tokens = state.casefold().removesuffix("_bound").split("_")
    return all(token in STATE_COFACTORS for token in tokens)


def audit_constructs(observed, saturation, exceptions):
    by_protein = defaultdict(set)
    for gene, _, construct in observed:
        by_protein[gene].add(construct)
    print("\nProteins with multiple raw constructs")
    for gene, constructs in sorted(by_protein.items()):
        if len(constructs) > 1:
            print(f"{gene}: {', '.join(sorted(constructs))}")

    print("\nState-specific curated range checks")
    cache = {}
    used_exceptions = set()
    blocked = set()
    for (gene, state, construct), paths in sorted(observed.items()):
        ensemble = saturation / gene / "ensemble_mode"
        if state.casefold() == "free" or is_cofactor_state(state):
            module, read_ranges = "stability", stability_ranges
        elif state.casefold() == "complex" or state.casefold().endswith("_complex"):
            module, read_ranges = "local_interactions", interaction_ranges
        else:
            print(f"ERROR unsupported_state {gene} {state} {construct}: expected free, complex, *_complex or supported cofactors separated by _ (optional _bound)")
            for path in sorted(paths):
                print(f"  {path}")
            blocked.add((gene, state, construct))
            continue
        cache_key = (gene, module)
        if cache_key not in cache:
            curated = read_ranges(ensemble)
            reference_module = module
            if module == "stability" and not curated:
                curated = sasa_ranges(ensemble)
                if curated:
                    reference_module = "sas"
                    print(f"INFO {gene}: using {ensemble / reference_module} for {state.casefold()}-state residue ranges")
            cache[cache_key] = (reference_module, curated)
        reference_module, curated = cache[cache_key]
        if tuple(parse_construct(construct)[1]) in curated:
            continue
        issue = "range_mismatch" if curated else "no_curated_range"
        key = (gene.casefold(), state, construct, issue)
        reference = "; ".join(", ".join(ranges) for ranges in sorted(curated)) or "unavailable"
        if key in exceptions:
            used_exceptions.add(key)
            status = "WAIVED"
        else:
            status = "ERROR"
            blocked.add((gene, state, construct))
        print(f"{status} {issue} {gene} {state} {construct} | {ensemble / reference_module}: {reference}")
        if key in exceptions:
            print(f"  Reason: {exceptions[key]}")
        for path in sorted(paths):
            print(f"  {path}")
    for gene, state, construct, issue in sorted(exceptions.keys() - used_exceptions):
        print(f"WARNING unused exception: {gene} {state} {construct} {issue}")
    print(f"{len(by_protein)} proteins scanned; {len(blocked)} construct errors; {len(used_exceptions)} waived")
    return blocked


def canonical_force_field(value):
    return "CHARMM36m" if value in {"CHARMM36", "CHARMM36m"} else value


def curated_length(curated, force_field):
    fields = curated.get("simulation_force_field")
    lengths = curated.get("simulation_length")
    fields = fields if isinstance(fields, list) else [fields]
    lengths = lengths if isinstance(lengths, list) else [lengths]
    if len(fields) != len(lengths):
        return None
    matching = {length for field, length in zip(fields, lengths)
                if isinstance(field, str) and canonical_force_field(field) == force_field
                and type(length) in (int, float) and 0 < length < float("inf")}
    return next(iter(matching)) if len(matching) == 1 else None


def write_metadata(yaml, saturation, destination, gene, runs):
    curated_path = saturation / gene / "ensemble_mode" / "metadata.yaml"
    curated = yaml.safe_load(curated_path.read_text())
    target = destination / gene / "metadata.yaml"
    metadata = yaml.safe_load(target.read_text()) if target.exists() else {}
    for key in ("uniprot_ac", "refseq_id", "curators", "reference", "ensemble_files"):
        if curated.get(key):
            metadata.setdefault(key, curated[key])
    transcript = (curated.get("ensembl_transcript_id") or curated.get("transcript_ID")
                  or (curated.get("transcript_id")))
    if isinstance(transcript, str) and transcript.strip():
        metadata.setdefault("ensembl_transcript_id", transcript)
    for key in ("uniprot_ac", "refseq_id", "curators"):
        if not metadata.get(key):
            raise ValueError(f"{curated_path}: missing {key}")
    if not metadata.get("ensembl_transcript_id"):
        print(f"WARNING {gene}: no curated Ensembl transcript ID")

    simulations = metadata.setdefault("simulations", [])
    by_construct = {item.get("construct_id") or normalize_construct(
        "_".join([item["structure_source"], *item["construct_ranges"]])
    ): item for item in simulations}
    for construct, replicate, force_field in runs:
        source, ranges = parse_construct(construct)
        if construct not in by_construct:
            simulation = {"id": construct, "construct_id": construct, "structure_source": source,
                          "construct_ranges": ranges, "simulation_force_field": force_field,
                          "replicates": []}
            by_construct[construct] = simulation
            simulations.append(simulation)
        simulation = by_construct[construct]
        existing_field = simulation.get("simulation_force_field", simulation.get("force_field", force_field))
        if canonical_force_field(existing_field) != force_field:
            raise ValueError(f"{construct}: imported force field {force_field} conflicts with {existing_field}")
        simulation["simulation_force_field"] = force_field
        if "simulation_length" not in simulation and "reported_length_ns" not in simulation:
            length = curated_length(curated, force_field)
            if length is None:
                print(f"WARNING {gene} {construct}: no unambiguous curated length for {force_field}")
            else:
                simulation["simulation_length"] = length
        if all(run["id"] != replicate for run in simulation["replicates"]):
            simulation["replicates"].append({"id": replicate})

    serialized = yaml.safe_dump(metadata, sort_keys=False, allow_unicode=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as temp:
        staged = Path(temp) / "metadata.yaml"
        staged.write_text(serialized)
        staged.replace(target)
    print(f"METADATA {target}")


def qc_source(folder, filename):
    preferred = folder / filename
    if filename in ALTERNATES and (not preferred.is_file() or preferred.stat().st_size == 0):
        return folder / ALTERNATES[filename]
    return preferred


def matches_destination(folder, target):
    for filename, module in FILES.items():
        source = qc_source(folder, filename)
        destination = target / module / filename
        if not (source.is_file() and source.stat().st_size > 0 and destination.is_file()
                and filecmp.cmp(source, destination, shallow=False)):
            return False
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", nargs="?", type=Path, help="Root of mavisp_ensemble_md_data")
    parser.add_argument("--source", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--saturation", type=Path, default=DEFAULT_SATURATION,
                        help="MAVISp data root used to select ensemble-mode entries")
    for field in ("project", "gene", "state", "construct", "force-field"):
        parser.add_argument(f"--{field}", help=f"Only import this {field.replace('-', ' ')}")
    parser.add_argument("--exceptions", type=Path, help="TSV of reviewed construct exceptions")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--apply", action="store_true", help="Copy files after checking all matching runs")
    mode.add_argument("--audit-constructs", action="store_true",
                      help="Report raw and curated MD construct differences without copying files")
    parser.add_argument("--skip-errors", action="store_true",
                        help="With --apply, copy only runs that pass all checks")
    parser.add_argument("--generate-metadata", action="store_true",
                        help="With --apply, create or update protein metadata for successful runs")
    args = parser.parse_args()
    if args.generate_metadata:
        if not args.apply:
            parser.error("--generate-metadata requires --apply")
        try:
            import yaml
        except ImportError:
            parser.error("--generate-metadata requires PyYAML")
    if args.skip_errors and not args.apply:
        parser.error("--skip-errors requires --apply")
    if args.destination is None and not args.audit_constructs:
        parser.error("destination is required for importing")
    if not args.source.is_dir():
        parser.error(f"Source directory is unavailable: {args.source}")

    if not args.saturation.is_dir():
        parser.error(f"MAVISp data directory is unavailable: {args.saturation}")
    try:
        genes = ensemble_genes(args.saturation)
        exceptions = read_exceptions(args.exceptions)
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

    runs = defaultdict(list)
    failed_runs = []
    observed = defaultdict(set)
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
            failed_runs.append(folder)
            errors += 1
            continue
        gene = genes[gene.casefold()]
        key = (gene, construct_id, f"md_rep{match[1]}")
        runs[key].append((state, folder / "Mol_An"))
        observed[(gene, state, construct_id)].add(folder.parents[2])

    blocked = audit_constructs(observed, args.saturation, exceptions)
    errors += len(blocked)
    if args.audit_constructs:
        if errors:
            parser.exit(1, f"Audit found {errors} errors.\n")
        return

    if not runs and not errors:
        if skipped or variants:
            print(f"No eligible runs to import. Skipped {skipped} md directories without XTC files "
                  f"and {variants} variant runs.")
            return
        parser.exit(1, "No matching md directories found.\n")

    plans = []
    unchanged = 0
    for (gene, construct, replicate), folders in sorted(runs.items()):
        target = args.destination / gene / construct / replicate / "timeseries"
        run_errors = errors
        copies = []
        run_unchanged = 0
        if len(folders) != 1:
            matches = [(state, folder) for state, folder in folders
                       if (gene, state, construct) not in blocked and matches_destination(folder, target)]
            if matches:
                print(f"WARNING {target}: multiple source runs; existing XVGs match an eligible source")
                matched = {folder for _, folder in matches}
                for _, folder in folders:
                    status = "matches existing files" if folder in matched else "competing source"
                    print(f"  {folder} ({status})")
                unchanged += len(FILES)
                plans.append(((gene, construct, replicate), matches[0][1].parent, []))
                continue
            else:
                print(f"ERROR {target}: multiple source runs")
                for _, folder in folders:
                    print(f"  {folder}")
                errors += 1
        for _, folder in folders:
            if not folder.is_dir():
                print(f"ERROR missing Mol_An directory: {folder}")
                errors += 1
                continue
            for filename, module in FILES.items():
                source = qc_source(folder, filename)
                destination = target / module / filename
                if not source.is_file() or source.stat().st_size == 0:
                    expected = f"{folder / filename} or {source}" if source.name != filename else str(source)
                    print(f"ERROR missing or empty required XVG: {expected}")
                    errors += 1
                    continue
                if destination.exists() or destination.is_symlink():
                    if destination.is_file() and filecmp.cmp(source, destination, shallow=False):
                        run_unchanged += 1
                        continue
                    print(f"ERROR destination already exists with different content: {destination}")
                    print(f"  Source: {source}")
                    errors += 1
                    continue
                copies.append((source, destination))
        if errors != run_errors or any((gene, state, construct) in blocked for state, _ in folders):
            failed_runs.extend(folder.parent for _, folder in folders)
            continue
        _, folder = folders[0]
        unchanged += run_unchanged
        plans.append(((gene, construct, replicate), folder.parent, copies))
        for source, destination in copies:
            print(f"{'PLAN' if args.apply else 'WOULD COPY'} {source} -> {destination}")

    to_copy = sum(len(copies) for _, _, copies in plans)
    print(f"{len({gene for gene, _, _ in runs})} genes, {len(runs)} gene/construct/replicate groups "
          f"· {to_copy} to copy · {unchanged} unchanged · {skipped} skipped without XTC · "
          f"{variants} variant runs skipped · {errors} errors")
    if errors and not args.skip_errors:
        parser.exit(1, "Import blocked before copying. Resolve the errors and rerun.\n")
    if args.apply:
        copied = 0
        completed = 0
        metadata_runs = defaultdict(list)
        for (gene, construct, replicate), folder, copies in plans:
            published = []
            try:
                for source, destination in copies:
                    copy_new(source, destination)
                    published.append(destination)
            except OSError as error:
                print(f"ERROR could not copy {source} to {destination}: {error}")
                for path in reversed(published):
                    try:
                        path.unlink()
                    except OSError as cleanup_error:
                        print(f"ERROR could not remove incomplete run file {path}: {cleanup_error}")
                failed_runs.append(folder)
                if not args.skip_errors:
                    break
                continue
            copied += len(published)
            completed += 1
            if args.generate_metadata:
                force_field = canonical_force_field(folder.parent.name)
                metadata_runs[gene].append((construct, replicate, force_field))
        print(f"Copied {copied} files across {completed} eligible runs (including unchanged runs).")
        metadata_errors = 0
        for gene, imported in sorted(metadata_runs.items()):
            try:
                write_metadata(yaml, args.saturation, args.destination, gene, imported)
            except (OSError, KeyError, TypeError, ValueError, AttributeError, yaml.YAMLError) as error:
                print(f"ERROR {gene}: could not generate metadata: {error}")
                metadata_errors += 1
        if failed_runs:
            for folder in sorted(failed_runs):
                print(f"SKIPPED ERROR: {folder}")
            parser.exit(1, f"Import finished with {len(failed_runs)} runs skipped due to errors.\n")
        if metadata_errors:
            parser.exit(1, f"Metadata generation failed for {metadata_errors} proteins.\n")


if __name__ == "__main__":
    main()
