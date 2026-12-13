# SPDX-License-Identifier: GPL-3.0-or-later
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed without any warranty. See the GNU General
# Public License for details.

"""Validate a curated simulation tree and export quality-control plot data."""

import argparse
import json
from pathlib import Path
import re
import sys
from urllib.parse import quote, urlparse

import numpy as np
import pandas as pd
import yaml

from construct_names import normalize_construct, parse_construct, structure_family

MODULES = {
    "rmsd_mainchain": ("timeseries", "Main-chain RMSD"),
    "rg_ca": ("timeseries", "Cα radius of gyration"),
    "mindist": ("timeseries", "Minimum distance"),
    "rmsf": ("per_residue", "RMSF by residue"),
}
PREVIEW_POINTS = 1000
MINDIST_CUTOFF_NM = 0.9


def read_xvg(path):
    axes = {}
    legends = {}
    subtitle = ""
    rows = []
    width = None
    for line_number, line in enumerate(path.read_text().splitlines(), 1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("@"):
            axis = re.fullmatch(r'@\s+([xy])axis\s+label\s+"([^"]+)"', line)
            legend = re.fullmatch(r'@\s+s(\d+)\s+legend\s+"([^"]+)"', line)
            description = re.fullmatch(r'@\s+subtitle\s+"([^"]+)"', line)
            if axis:
                axes[axis[1]] = axis[2]
            if legend:
                legends[int(legend[1])] = legend[2]
            if description:
                subtitle = description[1]
            continue
        try:
            values = [float(value) for value in line.split()]
        except ValueError as error:
            raise ValueError(f"{path}:{line_number}: expected numeric XVG columns") from error
        width = width or len(values)
        if len(values) != width or width < 2:
            raise ValueError(f"{path}:{line_number}: inconsistent XVG column count")
        rows.append(values)
    if not rows or axes.keys() != {"x", "y"}:
        raise ValueError(f"{path}: expected data and x/y axis labels")
    values = np.asarray(rows)
    if not np.isfinite(values).all() or np.any(np.diff(values[:, 0]) <= 0):
        raise ValueError(f"{path}: expected finite values and strictly increasing x values")
    names = [legends.get(i, f"Series {i + 1}") for i in range(width - 1)]
    if len(set(names)) != len(names) or "x" in names:
        raise ValueError(f"{path}: duplicate or reserved series label")
    return pd.DataFrame(values, columns=["x", *names]), axes, subtitle


def analysis_for(folder, release, module, title, source, tables):
    data, axes, subtitle = read_xvg(source)
    if module != "cluster_size":
        time_factors = {"Time (fs)": 1e-6, "Time (ps)": 1e-3,
                        "Time (ns)": 1.0, "Time (µs)": 1e3, "Time (us)": 1e3}
        if axes["x"] not in time_factors:
            raise ValueError(f"{source}: expected a time axis with explicit units")
        data["x"] *= time_factors[axes["x"]]
        axes["x"] = "Time (ns)"
    row_count = len(data)
    minimum_distance = data.iloc[:, 1:].min().min() if module == "mindist" else None
    limit = 5000 if module == "cluster_id" else PREVIEW_POINTS
    if row_count > limit:
        indices = np.linspace(0, row_count - 1, limit, dtype=int)
        data = data.iloc[indices]
    relative = Path("plots") / folder / module / source.with_suffix(".csv").name
    tables[release / relative] = data
    record = {
        "title": title,
        "source": source.name,
        "series_file": relative.as_posix(),
        "x_label": axes["x"],
        "y_label": axes["y"],
        "input_points": row_count,
        "plotted_points": len(data),
    }
    if module == "cluster_id":
        record["chart"] = "cluster_assignment"
        record["sampled_frame_count"] = row_count - int(data["x"].iloc[0] == 0)
    if module == "cluster_size":
        record["chart"] = "bar"
    if module == "mindist":
        if axes["y"] != "Distance (nm)":
            raise ValueError(f"{source}: expected minimum distance in nm")
        record["cutoff_nm"] = MINDIST_CUTOFF_NM
        record["minimum_observed_nm"] = minimum_distance
    if subtitle:
        record["description"] = subtitle
    return record


def rmsf_summary(folder, release, sources, tables, window_ns):
    profiles = []
    residues = None
    for source in sources:
        profile, axes, _ = read_xvg(source)
        positions = profile["x"].to_numpy()
        if profile.shape[1] != 2 or axes["x"] != "Residue" or axes["y"] not in {"(nm)", "RMSF (nm)"}:
            raise ValueError(f"{source}: expected one residue-indexed RMSF series in nm")
        if residues is not None and not np.array_equal(residues, positions):
            raise ValueError(f"{source}: residue positions differ from {sources[0].name}")
        residues = positions
        profiles.append(profile.iloc[:, 1].to_numpy())
    values = np.asarray(profiles)
    mean = values.mean(axis=0)
    data = pd.DataFrame({"x": residues, "Mean RMSF": mean})
    if len(profiles) > 1:
        std = values.std(axis=0, ddof=1)
        data["lower"] = mean - std
        data["upper"] = mean + std
    relative = Path("plots") / folder / "rmsf" / "mean.csv"
    tables[release / relative] = data
    window_label = f"{window_ns:g} ns windows" if window_ns is not None else "windows"
    description = f"Mean across {len(profiles)} {window_label}."
    if len(profiles) > 1:
        description += " Shading shows ±1 sample standard deviation across windows."
    return {
        "title": "RMSF by residue",
        "series_file": relative.as_posix(),
        "x_label": "Residue",
        "y_label": "RMSF (nm)",
        "description": description,
    }


def read_cluster_model(path):
    atoms = []
    alpha_carbons = {}
    for line in path.read_text().splitlines():
        if not line.startswith("ATOM  "):
            continue
        coords = [float(line[start:start + 8]) for start in (30, 38, 46)]
        if line[12:16].strip() == "CA":
            residue = line[17:27]
            if residue in alpha_carbons:
                raise ValueError(f"{path}: duplicate Cα for {residue.strip()}")
            alpha_carbons[residue] = coords
        atoms.append((line, coords))
    if len(alpha_carbons) < 3:
        raise ValueError(f"{path}: expected at least three Cα atoms")
    return atoms, alpha_carbons


def cluster_overlay(directory, folder, release, assets):
    paths = sorted(directory.glob("clusters_*_*.pdb"))
    if not paths:
        return None
    models = []
    reference = None
    for path in paths:
        atoms, alpha_carbons = read_cluster_model(path)
        coords = np.array([position for _, position in atoms])
        if reference is None:
            reference = alpha_carbons
            target = np.array(list(reference.values()))
            target_center = target.mean(axis=0)
        else:
            if alpha_carbons.keys() != reference.keys():
                raise ValueError(f"{path}: Cα residues differ from {paths[0].name}")
            mobile = np.array([alpha_carbons[residue] for residue in reference])
            mobile_center = mobile.mean(axis=0)
            left, _, right = np.linalg.svd((mobile - mobile_center).T @ (target - target_center))
            left[:, -1] *= np.linalg.det(left @ right)
            coords = (coords - mobile_center) @ left @ right + target_center
        relative = Path("structures") / folder / path.name
        assets[release / relative] = "".join(
            f"{line[:30]}{x:8.3f}{y:8.3f}{z:8.3f}{line[54:]}\n"
            for (line, _), (x, y, z) in zip(atoms, coords)
        ) + "END\n"
        models.append({"label": f"Cluster {path.stem.split('_')[1]}",
                       "path": relative.as_posix()})
    return {"title": "Cluster structures", "models": models,
            "description": f"Representatives were aligned by matching Cα atoms to {models[0]['label'].lower()}."}


def stability_movie(directory, folder, release, assets):
    paths = sorted(directory.glob("*.pdb"))
    if not paths:
        return None
    if len(paths) != 1:
        raise ValueError(f"{directory}: expected one multi-model PDB for stability frames")
    path = paths[0]
    frames, times = [], []
    atoms = None
    time_ns = None
    reference = None
    for line in path.read_text().splitlines():
        if line.startswith("TITLE"):
            match = re.search(r"\bt=\s*([0-9]+(?:\.[0-9]+)?)", line)
            if match:
                time_ns = float(match[1]) / 1000
        elif line.startswith("MODEL"):
            if atoms is not None:
                raise ValueError(f"{path}: MODEL before ENDMDL")
            atoms = []
        elif line.startswith("ENDMDL"):
            if not atoms:
                raise ValueError(f"{path}: missing backbone atoms in a MODEL")
            identity = [atom[12:27] for atom in atoms]
            if reference is None:
                reference = identity
            elif identity != reference:
                raise ValueError(f"{path}: backbone atom selection or order differs between models")
            frames.append(f"MODEL {len(frames) + 1:8d}\n" + "\n".join(atoms) + "\nENDMDL\n")
            times.append(time_ns)
            atoms, time_ns = None, None
        elif (atoms is not None and line.startswith("ATOM  ")
              and line[12:16].strip() in {"N", "CA", "C", "O"}):
            atoms.append(line)
    if atoms is not None or len(frames) < 2:
        raise ValueError(f"{path}: expected at least two complete MODEL/ENDMDL blocks")
    relative = Path("structures") / folder / "frames" / path.name
    assets[release / relative] = "".join(frames)
    return {
        "title": "Stability frames",
        "source": path.name,
        "movie_file": relative.as_posix(),
        "frame_times_ns": times,
    }


def sasa_profile(source, folder, release, assets):
    columns = ["residue", "acc_average", "acc_std"]
    try:
        table = pd.read_csv(source, usecols=columns)[columns].apply(pd.to_numeric)
    except ValueError as error:
        raise ValueError(f"{source}: {error}") from error
    residues = table["residue"]
    if (table.empty or not np.isfinite(table.to_numpy()).all()
            or (residues % 1 != 0).any() or (residues < 1).any()
            or residues.duplicated().any() or (table["acc_std"] < 0).any()):
        raise ValueError(f"{source}: expected unique positive integer residues, finite values and nonnegative SD")
    table["residue"] = residues.astype(int)
    relative = Path("plots") / folder / "sasa" / "acc_REL.csv"
    assets[release / relative] = table.sort_values("residue")
    return {"title": "Relative side-chain solvent accessibility",
            "source": source.name, "sasa_file": relative.as_posix()}


def initial_structure_confidence(source, movie, folder, release, assets):
    columns = ["chain", "resnum", "resname", "pLDDT"]
    try:
        table = pd.read_csv(source, usecols=columns, keep_default_na=False)[columns]
        table["resnum"] = pd.to_numeric(table["resnum"])
        table["pLDDT"] = pd.to_numeric(table["pLDDT"])
    except ValueError as error:
        raise ValueError(f"{source}: {error}") from error
    if (table.empty or not np.isfinite(table[["resnum", "pLDDT"]].to_numpy()).all()
            or (table["resnum"] % 1 != 0).any() or (table["resnum"] < 1).any()
            or not table["pLDDT"].between(0, 100).all()
            or table.duplicated(["chain", "resnum"]).any()):
        raise ValueError(f"{source}: expected unique chain/residue keys and pLDDT scores from 0 to 100")
    initial = assets[release / movie["movie_file"]].split("ENDMDL\n", 1)[0] + "ENDMDL\n"
    residues = pd.DataFrame([
        (line[21].strip(), int(line[22:26]), line[17:20].strip())
        for line in initial.splitlines()
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA" and line[26] == " "
    ], columns=columns[:3])
    matched = residues.merge(table, on=columns[:3], how="inner", validate="one_to_one")
    if matched.empty:
        raise ValueError(f"{source}: no pLDDT entries match the initial structure by chain, position and residue name")
    pdb_path = Path("structures") / folder / "initial_structure.pdb"
    data_path = Path("plots") / folder / "alphafold" / source.name
    assets[release / pdb_path] = initial
    assets[release / data_path] = matched
    return {
        "title": "Initial structure colored by AlphaFold pLDDT",
        "source": source.name,
        "confidence_model": pdb_path.as_posix(),
        "confidence_file": data_path.as_posix(),
        "matched_residues": len(matched),
        "structure_residues": len(residues),
    }


def psn_analysis(source, movie, folder, release, assets):
    columns = ["Variant_Sites", "Variants", "Response_Sites"]
    table = pd.read_csv(source, sep="\t", usecols=columns, dtype=str, keep_default_na=False)[columns]
    if table.empty:
        raise ValueError(f"{source}: no PSN response rows")
    variants = {}
    for number, (site, mutations, responses) in enumerate(table.itertuples(index=False, name=None), 2):
        response_set = list(dict.fromkeys(label.strip() for label in responses.split(",") if label.strip()))
        if any(not re.fullmatch(r"[A-Z][1-9][0-9]*", label) for label in response_set):
            raise ValueError(f"{source}:{number}: invalid response residue label")
        for mutation in map(str.strip, mutations.split(",")):
            match = re.fullmatch(r"[A-Z]([1-9][0-9]*)[A-Z]", mutation)
            if not match or match[1] != site.strip():
                raise ValueError(f"{source}:{number}: variant {mutation!r} does not match site {site!r}")
            if mutation in variants and variants[mutation] != response_set:
                raise ValueError(f"{source}:{number}: conflicting responses for {mutation}")
            variants[mutation] = response_set
    pdb_path = Path("structures") / folder / "initial_structure.pdb"
    initial = assets[release / movie["movie_file"]].split("ENDMDL\n", 1)[0] + "ENDMDL\n"
    assets[release / pdb_path] = initial
    data_path = Path("plots") / folder / "psn_path" / "variant_response.json"
    assets[release / data_path] = json.dumps(variants, separators=(",", ":")) + "\n"
    return {"title": "PSN mutation response", "source": source.name,
            "psn_file": data_path.as_posix(), "psn_structure": pdb_path.as_posix()}


def metapath_analysis(source, movie, folder, release, assets):
    columns = ["chain1", "resid1", "restype1", "group1",
               "chain2", "resid2", "restype2", "group2", "relative_recurrency"]
    table = pd.read_csv(source, usecols=columns, keep_default_na=False)[columns]
    numeric = ["resid1", "resid2", "relative_recurrency"]
    table[numeric] = table[numeric].apply(pd.to_numeric)
    if (table.empty or not np.isfinite(table[numeric].to_numpy()).all()
            or (table[["resid1", "resid2"]] % 1 != 0).any().any()
            or not table["relative_recurrency"].between(0, 100).all()):
        raise ValueError(f"{source}: expected integer residue positions and recurrency values from 0 to 100")

    pdb_path = Path("structures") / folder / "initial_structure.pdb"
    initial = assets[release / movie["movie_file"]].split("ENDMDL\n", 1)[0] + "ENDMDL\n"
    sites = {}
    for line in initial.splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
            key = (line[21].strip(), int(line[22:26]), line[17:20].strip())
            coords = [float(line[start:start + 8]) for start in (30, 38, 46)]
            sites.setdefault(key, []).append(coords)
    links = []
    for row in table.itertuples(index=False):
        endpoints = []
        for chain, resid, restype, group in (
            (row.chain1, row.resid1, row.restype1, row.group1),
            (row.chain2, row.resid2, row.restype2, row.group2),
        ):
            key = (str(chain).strip(), int(resid), str(restype).strip())
            matches = sites.get(key, [])
            if len(matches) != 1:
                raise ValueError(f"{source}: could not uniquely locate {key} in the initial structure")
            endpoints.append({"chain": key[0], "resi": key[1], "resname": key[2],
                              "group": group, "xyz": dict(zip("xyz", matches[0]))})
        links.append({"endpoints": endpoints, "recurrency": row.relative_recurrency})
    data_path = Path("plots") / folder / "psn_path" / "metapath.json"
    assets[release / pdb_path] = initial
    assets[release / data_path] = json.dumps(links, separators=(",", ":")) + "\n"
    return {"title": "PSN metapath", "source": source.name,
            "metapath_file": data_path.as_posix(), "psn_structure": pdb_path.as_posix()}


def psn_interactions(source, folder, release, assets):
    columns = ["system1", "resid1", "resname1", "group1",
               "system2", "resid2", "resname2", "group2", "strength"]
    # The curated ACPSN export has no header.
    table = pd.read_csv(source, header=None, keep_default_na=False)
    if table.empty or table.shape[1] != len(columns):
        raise ValueError(f"{source}: expected nine ACPSN columns")
    table.columns = columns
    numeric = ["resid1", "resid2", "strength"]
    table[numeric] = table[numeric].apply(pd.to_numeric)
    residues = table[["resid1", "resid2"]]
    if (not np.isfinite(table[numeric].to_numpy()).all()
            or (residues % 1 != 0).any().any() or (residues < 1).any().any()):
        raise ValueError(f"{source}: expected positive integer residue IDs and finite interaction strengths")
    table[["resid1", "resid2"]] = residues.astype(int)
    relative = Path("plots") / folder / "psn" / source.name
    assets[release / relative] = table
    return {"title": "PSN interaction strengths", "source": source.name,
            "psn_interactions_file": relative.as_posix()}


def psn_structure(movie, folder, release, assets):
    pdb_path = Path("structures") / folder / "initial_structure.pdb"
    initial = assets[release / movie["movie_file"]].split("ENDMDL\n", 1)[0] + "ENDMDL\n"
    assets[release / pdb_path] = initial
    sites = {}
    for line in initial.splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA" and line[26] == " ":
            position = int(line[22:26])
            coords = [float(line[start:start + 8]) for start in (30, 38, 46)]
            sites.setdefault(position, []).append({
                "chain": line[21].strip(), "resi": position, "resname": line[17:20].strip(),
                "xyz": dict(zip("xyz", coords)),
            })
    return pdb_path, sites


def resolve_psn_node(node, sites, source, name=None):
    match = re.fullmatch(r"(.+?)([0-9]+)", node)
    if not match:
        raise ValueError(f"{source}: invalid PSN node {node!r}")
    prefix, position = match[1], int(match[2])
    matches = [site for site in sites.get(position, [])
               if (prefix == "SYSTEM" or site["chain"] == prefix)
               and (name is None or site["resname"] == name)]
    if len(matches) != 1:
        raise ValueError(f"{source}: could not uniquely map {node} to the initial structure")
    return matches[0]


def psn_node_metric(source, metric, title, pdb_path, sites, folder, release, assets):
    table = pd.read_csv(source, usecols=["node", "name", metric], keep_default_na=False)
    values = pd.to_numeric(table[metric])
    if (table.empty or table["node"].duplicated().any()
            or not np.isfinite(values).all() or (values < 0).any()
            or (metric == "hubs" and (values % 1 != 0).any())):
        raise ValueError(f"{source}: expected unique nodes and valid nonnegative {metric} values")
    rows = []
    for node, name, value in zip(table["node"], table["name"], values):
        site = resolve_psn_node(node, sites, source, name)
        rows.append((site["chain"], site["resi"], name, int(value) if metric == "hubs" else value))
    data_path = Path("plots") / folder / "psn" / source.name
    assets[release / data_path] = pd.DataFrame(rows, columns=["chain", "resid", "resname", "value"])
    return {"title": title, "source": source.name, "metric": metric,
            "psn_node_file": data_path.as_posix(), "psn_structure": pdb_path.as_posix()}


def psn_edge_betweenness(source, pdb_path, sites, folder, release, assets):
    table = pd.read_csv(source, usecols=["edge", "edge_betweenness"], keep_default_na=False)
    values = pd.to_numeric(table["edge_betweenness"])
    if table.empty or not np.isfinite(values).all() or (values < 0).any():
        raise ValueError(f"{source}: expected nonnegative edge betweenness values")
    edges = []
    for pair, value in zip(table["edge"], values):
        nodes = pair.split(",")
        if len(nodes) != 2:
            raise ValueError(f"{source}: expected two nodes in edge {pair!r}")
        endpoints = [resolve_psn_node(node.strip(), sites, source) for node in nodes]
        edges.append({"endpoints": endpoints, "value": value})
    data_path = Path("plots") / folder / "psn" / "edge_betweenness.json"
    assets[release / data_path] = json.dumps(edges, separators=(",", ":")) + "\n"
    return {"title": "PSN edge betweenness", "source": source.name,
            "psn_edge_file": data_path.as_posix(), "psn_structure": pdb_path.as_posix()}


def clustering_metadata(directory):
    path = directory / "metadata.yaml"
    if not path.is_file():
        return {}
    fields = ("software", "method", "rmsd_atom_selection", "rmsd_cutoff_nm",
              "mean_pairwise_rmsd_nm", "frame_count")
    metadata = yaml.safe_load(path.read_text())
    block = metadata.get("clustering", {}) if isinstance(metadata, dict) else None
    if not isinstance(block, dict):
        raise ValueError(f"{path}: expected a clustering mapping")
    for key in ("software", "method", "rmsd_atom_selection"):
        if key in block and (not isinstance(block[key], str) or not block[key].strip()):
            raise ValueError(f"{path}: {key} must be a nonempty string")
    for key in ("rmsd_cutoff_nm", "mean_pairwise_rmsd_nm"):
        if key in block:
            value = block[key]
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not np.isfinite(value) or value < 0:
                raise ValueError(f"{path}: {key} must be finite and nonnegative")
    if "frame_count" in block and (type(block["frame_count"]) is not int or block["frame_count"] <= 0):
        raise ValueError(f"{path}: frame_count must be a positive integer")
    return {key: block[key] for key in fields if key in block}


def validate_cluster_counts(sources):
    assignments, _, _ = read_xvg(sources["cluster_id"])
    sizes, _, _ = read_xvg(sources["cluster_size"])
    if assignments.shape[1] != 2 or sizes.shape[1] != 2:
        raise ValueError("expected one assignment or size series per XVG")
    observed = assignments.iloc[:, 1].value_counts().to_dict()
    declared = dict(sizes.itertuples(index=False, name=None))
    if observed != declared:
        raise ValueError(f"cluster sizes differ from the assignment counts: {declared} versus {observed}")


class Audit:
    def __init__(self):
        self.rows = []

    def add(self, status, protein, replicate, module, path, message="", *, construct=None):
        self.rows.append(dict(status=status, protein=protein, replicate=replicate,
                              module=module, path=str(path), message=message, construct=construct))

    def check(self, protein, replicate, module, path, parse, *, available=True, construct=None):
        if not available:
            self.add("NOT_AVAILABLE", protein, replicate, module, path, "Optional input absent", construct=construct)
            return None
        try:
            result = parse()
        except (OSError, KeyError, TypeError, ValueError, yaml.YAMLError, np.linalg.LinAlgError) as error:
            self.add("ERROR", protein, replicate, module, path, str(error), construct=construct)
            return None
        self.add("OK", protein, replicate, module, path, construct=construct)
        return result

    @property
    def failed(self):
        return any(row["status"] == "ERROR" for row in self.rows)

    def report(self, path=None):
        for row in self.rows:
            context = "/".join(filter(None, (row["protein"], row["construct"], row["replicate"], row["module"])))
            detail = f" — {row['path']}: {row['message']}" if row["message"] else ""
            print(f"{row['status']:<13} {context}{detail}")
        counts = {status: sum(row["status"] == status for row in self.rows)
                  for status in ("OK", "WARNING", "ERROR", "NOT_AVAILABLE")}
        print(" | ".join(f"{status}: {count}" for status, count in counts.items()))
        if path is not None:
            path.write_text(json.dumps({"summary": counts, "checks": self.rows}, indent=2) + "\n")


def validate_entry_metadata(protein):
    metadata = yaml.safe_load((protein / "metadata.yaml").read_text())
    for key in ("uniprot_ac", "refseq_id", "ensembl_transcript_id"):
        if key == "ensembl_transcript_id" and key not in metadata:
            continue
        if not isinstance(metadata[key], str) or not metadata[key].strip():
            raise ValueError(f"{key} must be a nonempty string")
    if not isinstance(metadata["curators"], dict) or not metadata["curators"]:
        raise ValueError("curators must contain at least one curator")
    if "reference" in metadata and (not isinstance(metadata["reference"], str)
                                    or not metadata["reference"].strip()):
        raise ValueError("reference must be a nonempty string when supplied")
    if "ensemble_files" in metadata:
        value = metadata["ensemble_files"]
        url = urlparse(value) if isinstance(value, str) else None
        if url is None or url.scheme not in {"https", "http"} or not url.netloc:
            raise ValueError("ensemble_files must be an HTTP(S) URL")
    simulations = metadata["simulations"]
    if not isinstance(simulations, list) or not simulations:
        raise ValueError("declare at least one construct under simulations")
    construct_ids = set()
    for simulation in simulations:
        validate_simulation_metadata(simulation)
        construct_id = simulation["construct_id"]
        if construct_id in construct_ids:
            raise ValueError(f"duplicate construct ID {construct_id!r}")
        construct_ids.add(construct_id)
    legacy = any(path.is_dir() for path in protein.glob("md_rep*"))
    if legacy and (len(simulations) != 1 or (protein / simulations[0]["construct_id"]).exists()):
        raise ValueError("move flat replicate folders into their declared construct before exporting")
    for path in protein.iterdir():
        if not path.is_dir() or path.name.startswith(".") or path.name.startswith("md_rep"):
            continue
        if path.name not in construct_ids:
            raise ValueError(f"undeclared construct folder: {path.name}")
    for simulation in simulations:
        directory = protein if legacy else protein / simulation["construct_id"]
        declared = {run["id"] for run in simulation["replicates"]}
        undeclared = {path.name for path in directory.glob("md_rep*") if path.is_dir()} - declared
        if undeclared:
            raise ValueError(f"{simulation['construct_id']}: undeclared replicate folders: "
                             + ", ".join(sorted(undeclared)))
    return metadata, simulations, legacy


def validate_simulation_metadata(simulation):
    # Accept earlier pilot metadata when exporting existing server data.
    for field, legacy in (("simulation_force_field", "force_field"),
                          ("simulation_length", "reported_length_ns")):
        if field not in simulation and legacy in simulation:
            simulation[field] = simulation[legacy]
    for key in ("structure_source", "simulation_force_field"):
        if not isinstance(simulation[key], str) or not simulation[key].strip():
            raise ValueError(f"{key} must be a nonempty string")
    if not isinstance(simulation["construct_ranges"], list) or not simulation["construct_ranges"]:
        raise ValueError("construct_ranges must contain at least one interval")
    ranges = simulation["construct_ranges"]
    source = simulation["structure_source"]
    candidate = simulation.get("construct_id") or "_".join([source, *ranges])
    normalized = normalize_construct(candidate)
    if "construct_id" in simulation and candidate != normalized:
        raise ValueError(f"construct_id must use the canonical name {normalized!r}")
    construct_source, construct_ranges = parse_construct(normalized)
    if structure_family(construct_source) != structure_family(source) or construct_ranges != ranges:
        raise ValueError(f"{normalized}: construct_id must match structure_source and construct_ranges")
    simulation["construct_id"] = normalized
    length = simulation.get("simulation_length")
    if "simulation_length" in simulation and (isinstance(length, bool) or not isinstance(length, (int, float))
                                               or not np.isfinite(length) or length <= 0):
        raise ValueError("simulation_length must be positive and finite")
    if "zenodo" in simulation:
        zenodo = simulation["zenodo"]
        if not isinstance(zenodo, dict) or not re.fullmatch(r"[1-9][0-9]*", str(zenodo.get("record_id"))):
            raise ValueError("Zenodo record_id must be numeric")
        if not isinstance(zenodo.get("doi"), str) or not zenodo["doi"].strip():
            raise ValueError("Zenodo doi must be a nonempty string")
    runs = simulation["replicates"]
    if not isinstance(runs, list) or not runs:
        raise ValueError("declare at least one replicate")
    ids = set()
    for run in runs:
        replicate = run["id"]
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", replicate):
            raise ValueError(f"invalid replicate ID {replicate!r}")
        if replicate in ids:
            raise ValueError(f"duplicate replicate ID {replicate!r}")
        ids.add(replicate)
        if "bundle" not in run:
            continue
        bundle = run["bundle"]
        if "zenodo" not in simulation:
            raise ValueError(f"{replicate}: a bundle requires a Zenodo record")
        if not isinstance(bundle, str) or not bundle.endswith(".zip") or Path(bundle).name != bundle:
            raise ValueError(f"{replicate}: expected a Zenodo ZIP filename")


def build_entry(protein, release, tables, window_ns, audit):
    validated = audit.check(protein.name, None, "metadata", protein / "metadata.yaml",
                            lambda: validate_entry_metadata(protein))
    if validated is None:
        return None
    metadata, simulations, legacy = validated
    entry = {
        "id": protein.name,
        "accession": metadata["uniprot_ac"],
        "refseq_id": metadata["refseq_id"],
        "ensembl_transcript_id": metadata.get("ensembl_transcript_id"),
        "curators": metadata["curators"],
        "reference": metadata.get("reference"),
        "constructs": [],
    }
    for simulation in simulations:
        entry["constructs"].append(build_construct(
            protein, metadata, simulation, legacy, release, tables, window_ns, audit,
        ))
    return entry


def build_construct(protein, metadata, simulation, legacy, release, tables, window_ns, audit):
    construct_id = simulation["construct_id"]
    construct_path = protein if legacy else protein / construct_id
    zenodo = simulation.get("zenodo", {})
    entry = {
        "id": construct_id,
        "structure_source": simulation["structure_source"],
        "construct": ", ".join(simulation["construct_ranges"]),
        "simulation_force_field": simulation["simulation_force_field"],
        "simulation_length": simulation.get("simulation_length"),
        "ensemble_files": simulation.get("ensemble_files") or metadata.get("ensemble_files")
                          or (f"https://doi.org/{zenodo['doi']}" if zenodo else None),
        "dataset_doi": zenodo.get("doi"),
        "replicates": [],
    }
    for run in simulation["replicates"]:
        replicate = run["id"]
        run_path = construct_path / replicate

        def check(module, path, parse, *, available=None):
            return audit.check(protein.name, replicate, module, path, parse,
                               available=path.exists() if available is None else available,
                               construct=construct_id)

        if not run_path.is_dir():
            audit.add("WARNING", protein.name, replicate, "replicate", run_path,
                      "Declared replicate has no local analysis folder", construct=construct_id)
        files = {}
        if bundle := run.get("bundle"):
            files["bundle"] = {
                "name": bundle,
                "url": f"https://zenodo.org/api/records/{quote(str(zenodo['record_id']), safe='')}"
                       f"/files/{quote(bundle, safe='')}/content",
            }
        folder = Path(protein.name) / construct_id / replicate
        rmsf = None
        quality_control = []
        for module, (category, title) in MODULES.items():
            directory = run_path / category / module
            sources = sorted(directory.glob("*.xvg"), key=lambda path: (
                int(match[1]) if (match := re.fullmatch(r"rmsf(\d+)", path.stem)) else 0,
                path.name,
            ))
            def parse_series():
                if not sources:
                    raise ValueError("expected at least one XVG file")
                if module == "rmsf":
                    return rmsf_summary(folder, release, sources, tables, window_ns)
                if len(sources) != 1:
                    raise ValueError("expected exactly one XVG file")
                return analysis_for(folder, release, module, title, sources[0], tables)

            analysis = check(module, directory, parse_series)
            if module == "rmsf":
                rmsf = analysis
            elif analysis:
                quality_control.append(analysis)
                if module == "mindist" and analysis["minimum_observed_nm"] <= analysis["cutoff_nm"]:
                    audit.add("WARNING", protein.name, replicate, module, sources[0],
                              f"minimum observed distance {analysis['minimum_observed_nm']:g} nm "
                              f"is at or below the {analysis['cutoff_nm']:g} nm cutoff", construct=construct_id)
        ensemble_analyses = []
        frames = run_path / "pdbs/frames"
        movie = check("stability_frames", frames, lambda: stability_movie(frames, folder, release, tables),
                      available=any(frames.glob("*.pdb")))
        has_initial = movie is not None and movie["frame_times_ns"][0] == 0

        def with_initial(parse):
            if not has_initial:
                raise ValueError("requires a valid 0 ns model in pdbs/frames")
            return parse()

        confidence = run_path / "per_residue/alphafold" / f"{metadata['uniprot_ac']}.csv"
        initial_confidence = check("alphafold", confidence, lambda: with_initial(
            lambda: initial_structure_confidence(confidence, movie, folder, release, tables),
        ))
        if initial_confidence:
            ensemble_analyses.append(initial_confidence)
            if initial_confidence["matched_residues"] != initial_confidence["structure_residues"]:
                audit.add("WARNING", protein.name, replicate, "alphafold", confidence,
                          f"{initial_confidence['matched_residues']} of "
                          f"{initial_confidence['structure_residues']} structure residues matched", construct=construct_id)

        sasa = run_path / "per_residue/sasa/acc_REL.csv"
        accessibility = check("sasa", sasa, lambda: sasa_profile(sasa, folder, release, tables))
        clustering = check("clustering_metadata", run_path / "metadata.yaml",
                           lambda: clustering_metadata(run_path)) or {}
        cluster_start = len(ensemble_analyses)
        cluster_sources = {}
        for category, filename, module, title in (
            ("timeseries", "clust_id.xvg", "cluster_id", "Cluster assignment over time"),
            ("summaries", "clust_size.xvg", "cluster_size", "Cluster sizes"),
        ):
            source = run_path / category / "clustering" / filename
            analysis = check(module, source,
                             lambda: analysis_for(folder, release, module, title, source, tables))
            if analysis:
                ensemble_analyses.append(analysis)
                cluster_sources[module] = source
                if clustering and module == "cluster_id":
                    sampled_count = analysis["sampled_frame_count"]
                    clustering["assignment_count"] = sampled_count
                    count = clustering.get("frame_count")
                    if count is not None and count != sampled_count:
                        audit.add("WARNING", protein.name, replicate, module, source,
                                  f"metadata declares {count} sampled frames, found {sampled_count} "
                                  "after excluding the 0 ns starting structure if present", construct=construct_id)
        if len(cluster_sources) == 2:
            check("clustering_consistency", cluster_sources["cluster_size"],
                  lambda: validate_cluster_counts(cluster_sources))
        representatives = run_path / "pdbs/clustering"
        overlay = check("cluster_structures", representatives,
                        lambda: cluster_overlay(representatives, folder, release, tables),
                        available=any(representatives.glob("clusters_*_*.pdb")))
        if overlay:
            ensemble_analyses.append(overlay)
            statistics = {}
            if rmsf:
                statistics["rmsf"] = rmsf["series_file"]
            if accessibility:
                statistics["sasa"] = accessibility["sasa_file"]
            if rmsf:
                ensemble_analyses.append({
                    **overlay,
                    "title": "Cluster structures colored by RMSF",
                    "rmsf_file": rmsf["series_file"],
                    "residue_statistics": statistics,
                })
            if accessibility:
                ensemble_analyses.append({
                    **overlay,
                    "title": "Cluster structures colored by solvent accessibility",
                    "sasa_color_file": accessibility["sasa_file"],
                    "residue_statistics": statistics,
                })
        if clustering:
            for analysis in ensemble_analyses[cluster_start:]:
                analysis["clustering"] = clustering
        if movie:
            ensemble_analyses.append(movie)
        if rmsf:
            ensemble_analyses.append(rmsf)
        if accessibility:
            ensemble_analyses.append(accessibility)

        psn = run_path / "per_residue/psn"
        interactions = psn / "acpsn_all.csv"
        analysis = check("psn_interactions", interactions,
                         lambda: psn_interactions(interactions, folder, release, tables))
        if analysis:
            ensemble_analyses.append(analysis)
        structure = psn_structure(movie, folder, release, tables) if has_initial else None
        for filename, metric, title in (
            ("hubs.txt_node.csv", "hubs", "PSN hubs by degree"),
            ("closeness.txt_node.csv", "closeness", "PSN closeness"),
            ("betweenness.txt_node.csv", "betweenness", "PSN betweenness"),
        ):
            source = psn / filename
            analysis = check(f"psn_{metric}", source, lambda: with_initial(
                lambda: psn_node_metric(source, metric, title, *structure, folder, release, tables),
            ))
            if analysis:
                ensemble_analyses.append(analysis)
        edges = psn / "edge_betweenness.txt_edge.csv"
        summaries = run_path / "summaries/psn_path"
        for module, source, parse in (
            ("psn_edge_betweenness", edges,
             lambda: psn_edge_betweenness(edges, *structure, folder, release, tables)),
            ("psn_mutation_response", summaries / "variant_response.tsv",
             lambda: psn_analysis(summaries / "variant_response.tsv", movie, folder, release, tables)),
            ("psn_metapath", summaries / "metapath.csv",
             lambda: metapath_analysis(summaries / "metapath.csv", movie, folder, release, tables)),
        ):
            analysis = check(module, source, lambda: with_initial(parse))
            if analysis:
                ensemble_analyses.append(analysis)

        entry["replicates"].append({"id": replicate, "files": files,
                                    "quality_control": quality_control,
                                    "ensemble_analyses": ensemble_analyses})
    return entry


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--report", type=Path, help="Write the validation report as JSON")
    parser.add_argument("--rmsf-window-ns", type=float, help="Common duration of input RMSF windows, if known")
    args = parser.parse_args()
    if args.rmsf_window_ns is not None and (not np.isfinite(args.rmsf_window_ns) or args.rmsf_window_ns <= 0):
        parser.error("--rmsf-window-ns must be positive and finite")
    entries, tables = [], {}
    audit = Audit()
    if not args.input.is_dir():
        parser.error(f"input directory does not exist: {args.input}")
    proteins = sorted(path for path in args.input.iterdir() if path.is_dir() and not path.name.startswith("."))
    if not proteins:
        parser.error(f"no protein folders found under {args.input}")
    for protein in proteins:
        entry = build_entry(protein, args.output, tables, args.rmsf_window_ns, audit)
        if entry:
            entries.append(entry)
    audit.report(args.report)
    if audit.failed:
        sys.exit("Validation failed. No release files were written.")
    if not args.dry_run:
        for path, data in tables.items():
            path.parent.mkdir(parents=True, exist_ok=True)
            if isinstance(data, str):
                path.write_text(data)
            else:
                data.to_csv(path, index=False)
        (args.output / "catalog.json").write_text(json.dumps({"entries": entries}, indent=2) + "\n")
    print(f"{'Validated' if args.dry_run else 'Exported'} {len(entries)} proteins and {len(tables)} plot and structure assets")


if __name__ == "__main__":
    main()
