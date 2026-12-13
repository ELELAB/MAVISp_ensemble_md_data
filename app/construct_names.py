# SPDX-License-Identifier: GPL-3.0-or-later
"""Construct naming shared by the ensemble importer and exporter."""

import re

# Source vocabulary used in MAVISp stability and local interactions.
STABILITY_SOURCES = ("AFDB", "AF2", "AF3", "PDB", "Mod", "AlphaFill")
INTERACTION_SOURCES = ("AFmulti", "AFmulti-Huri", "AFmulti-HuMAP",
                       "AFmulti-predictomes", "PDB_ID", "Mod-AF2", "Mod-AFDB", "Mod-AF3")
COFACTOR_CODES = ("ADP", "ATP", "GDP", "GTP", "NADH", "NAD+", "FADH", "FAD+",
                  "ZN", "MG", "CA", "MN", "FE2", "FE3")
PDB = r"[1-9][A-Z0-9]{3}"
SOURCES = "|".join(map(re.escape, (*STABILITY_SOURCES, *INTERACTION_SOURCES, "AF")))
SUFFIXES = "|".join(map(re.escape, COFACTOR_CODES))
INTERVAL = r"[1-9][0-9]*-[1-9][0-9]*"
CONSTRUCT_PATTERN = re.compile(
    rf"(?P<source>{SOURCES}|Mod(?:-{PDB})+|{PDB}(?:-(?:[A-Z]{{1,2}}|{SUFFIXES}))?)"
    rf"_(?P<ranges>{INTERVAL}(?:_{INTERVAL})*)"
)


def parse_construct(name):
    match = CONSTRUCT_PATTERN.fullmatch(name)
    if not match:
        raise ValueError(f"{name!r}: expected a MAVISp structure source and residue ranges, e.g. AFDB_312-394")
    source = {"AF": "AFDB", "PDB_ID": "PDB"}.get(match["source"], match["source"])
    ranges = match["ranges"].split("_")
    previous_end = 0
    for interval in ranges:
        start, end = map(int, interval.split("-"))
        if start > end or start <= previous_end:
            raise ValueError(f"{name!r}: construct ranges must be ordered and nonoverlapping")
        previous_end = end
    return source, ranges


def normalize_construct(name):
    source, ranges = parse_construct(name)
    return "_".join([source, *ranges])


def structure_family(source):
    if re.match(PDB, source):
        return "PDB"
    if source.startswith("Mod-"):
        return "Mod"
    return source
