# SPDX-License-Identifier: GPL-3.0-or-later
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed without any warranty. See the GNU General
# Public License for details.

"""Read-only browser for published MAVISp simulation files and analyses."""

import json
import os
from pathlib import Path
from urllib.parse import urlparse

import altair as alt
import numpy as np
import pandas as pd
import streamlit as st
import py3Dmol

AMINO_ACIDS = dict(zip(
    "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
    "ARNDCQEGHILKMFPSTWYV",
))
ROOT = Path(__file__).resolve().parent
CATALOG = Path(os.environ.get("MAVISP_ENSEMBLE_CATALOG", ROOT / "catalog.json"))
FILE_ROLES = {
    "bundle": ("Replicate bundle", "Simulation files packaged together as a ZIP."),
    "trajectory": ("Trajectory", "Coordinates over time for the selected replicate."),
    "topology": ("Topology", "Matching system topology or compiled run input."),
    "mdp": ("Production MDP", "GROMACS parameters for the production run."),
    "coordinates": ("Starting coordinates", "Coordinates with the matching atom order."),
    "topology_includes": ("Topology includes", "Additional files required by the topology."),
}
MODULES = ("Overview", "Quality control", "Ensemble analyses", "Simulation files")


def file_url(asset):
    """Use direct HTTP(S) links so trajectories never pass through Streamlit."""
    url = asset.get("url", "")
    parsed = urlparse(url)
    if parsed.scheme in {"http", "https"} and parsed.netloc:
        return url
    return None


def show_downloads(entry, replicate):
    st.subheader("Simulation files")
    st.caption(f"Files for {replicate['id']}. Use the matching trajectory and topology together.")
    if doi := entry.get("dataset_doi"):
        st.link_button(f"Cite dataset · {doi}", f"https://doi.org/{doi}")
    if repository := entry.get("ensemble_files"):
        if not entry.get("dataset_doi") or repository != f"https://doi.org/{entry['dataset_doi']}":
            st.link_button("Open simulation repository", repository)
    assets = replicate.get("files", {})
    has_bundle = file_url(assets.get("bundle", {})) is not None
    for role, (title, description) in FILE_ROLES.items():
        asset = assets.get(role, {})
        if not asset and (has_bundle or role not in {"trajectory", "topology", "mdp"}):
            continue
        with st.container(border=True):
            info, action = st.columns([3, 1], vertical_alignment="center")
            with info:
                st.markdown(f"**{title}**")
                st.caption(description)
                if asset.get("name"):
                    details = [asset["name"]]
                    if asset.get("size_bytes") is not None:
                        details.append(f"{asset['size_bytes'] / 1_000_000:,.1f} MB")
                    st.text(" · ".join(details))
                if asset.get("note"):
                    st.caption(asset["note"])
                if asset.get("sha256"):
                    with st.expander("SHA-256"):
                        st.code(asset["sha256"])
            with action:
                url = file_url(asset)
                if url:
                    label = "Download replicate bundle" if role == "bundle" else "Download"
                    st.link_button(label, url, width="stretch")
                else:
                    st.button("Awaiting file", disabled=True, key=role, width="stretch")


def plot_series(data, x_label, y_label, cutoff=None):
    base = alt.Chart(data).encode(x=alt.X("x:Q", title=x_label))
    line = base.mark_line(color="#087E83", strokeWidth=2).encode(
        y=alt.Y("y:Q", title=y_label, scale=alt.Scale(zero=False)),
        tooltip=[alt.Tooltip("x:Q", title=x_label, format=".2f"),
                 alt.Tooltip("y:Q", title=y_label, format=".3f")],
    )
    chart = line
    if {"lower", "upper"} <= set(data.columns):
        band = base.mark_area(color="#087E83", opacity=0.2).encode(
            y=alt.Y("lower:Q", title=y_label, scale=alt.Scale(zero=False)),
            y2="upper:Q",
        )
        chart = band + line
    if cutoff is not None:
        rule = alt.Chart(pd.DataFrame({"cutoff": [cutoff]})).mark_rule(
            color="#B45309", strokeDash=[2, 4], strokeWidth=2,
        ).encode(
            y=alt.Y("cutoff:Q", title=y_label, scale=alt.Scale(zero=False)),
            tooltip=alt.Tooltip("cutoff:Q", title="MDP interaction cutoff (nm)"),
        )
        chart = chart + rule
    st.altair_chart(chart.properties(height=280).interactive(), width="stretch")


def show_cluster_plot(data, analysis):
    if analysis["chart"] == "bar":
        chart = alt.Chart(data).mark_bar(color="#087E83").encode(
            x=alt.X("x:O", title="Cluster"),
            y=alt.Y("y:Q", title="Structures"),
            tooltip=[alt.Tooltip("x:O", title="Cluster"), alt.Tooltip("y:Q", title="Structures")],
        )
    else:
        chart = alt.Chart(data).mark_circle(size=20).encode(
            x=alt.X("x:Q", title=analysis["x_label"]),
            y=alt.Y("y:O", title="Cluster"),
            color=alt.Color("y:O", title="Cluster"),
            tooltip=[alt.Tooltip("x:Q", title=analysis["x_label"]),
                     alt.Tooltip("y:O", title="Cluster")],
        )
    st.altair_chart(chart.properties(height=280).interactive(), width="stretch")


def residue_color(value, minimum, maximum):
    fraction = (value - minimum) / (maximum - minimum) if maximum > minimum else 0.5
    stops = np.array([[68, 1, 84], [33, 145, 140], [253, 231, 37]])
    rgb = [round(np.interp(fraction, [0, 0.5, 1], channel)) for channel in stops.T]
    return "#{:02x}{:02x}{:02x}".format(*rgb)


def style_model_by_residue(viewer, model_index, pdb, profile, minimum, maximum):
    viewer.setStyle({"model": model_index}, {"cartoon": {"color": "#999999"}})
    residues = {}
    for line in pdb.splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA" and line[26] == " ":
            position = int(line[22:26])
            residues.setdefault(position, set()).add(line[21])
    for position, chains in residues.items():
        if position not in profile or len(chains) != 1:
            continue
        viewer.setStyle(
            {"model": model_index, "resi": position, "chain": next(iter(chains))},
            {"cartoon": {"color": residue_color(profile[position], minimum, maximum)}},
        )


def interactive_structure_html(viewer, pdb, confidence=None, highlights=None, links=None, residue_styles=None):
    """Add a sequence strip linked to residue picking in the 3Dmol canvas."""
    sequence = []
    seen = set()
    for line in pdb.splitlines():
        if not line.startswith("ATOM  ") or line[12:16].strip() != "CA":
            continue
        chain, position, insertion = line[21].strip(), int(line[22:26]), line[26].strip()
        key = (chain, position, insertion)
        if key in seen:
            continue
        seen.add(key)
        name = line[17:20].strip()
        residue = {"chain": chain, "resi": position, "icode": insertion,
                   "name": name, "letter": AMINO_ACIDS.get(name, "X")}
        if confidence is not None and not insertion and (chain, position) in confidence:
            residue["detail"] = f"pLDDT {confidence[chain, position]:.2f}"
        if highlights and key in highlights:
            residue["role"] = highlights[key]
        if residue_styles and key in residue_styles:
            residue.update(residue_styles[key])
        sequence.append(residue)
    viewer_html = viewer.write_html()
    picker = (ROOT / "residue_picker.js").read_text()
    residues = json.dumps(sequence).replace("<", "\\u003c")
    link_data = json.dumps(links).replace("<", "\\u003c")
    link_panel = '<div id="residue-links" aria-live="polite"></div>' if links is not None else ""
    link_selector = (
        '<div id="metapath-controls"><label for="metapath-residue">Network residue</label> '
        '<select id="metapath-residue"></select>'
        '<p><span class="metapath-selected">■</span> Selected residue · '
        '<span class="metapath-partner">■</span> Connected residue</p></div>'
        if links is not None else ""
    )
    return f"""
<style>
#residue-picker {{font: 14px system-ui, sans-serif; color: #17303B; margin: 4px 2px 12px}}
#residue-strip {{display: flex; flex-wrap: wrap; gap: 3px; max-height: 122px; overflow: auto}}
#residue-strip button {{min-width: 32px; border: 1px solid #c8d8dd; border-radius: 4px;
  background: #f0f6f7; color: #17303B; cursor: pointer; font-weight: 600; padding: 3px}}
#residue-strip button[data-role="Mutation site"] {{background: #9d174d; color: white}}
#residue-strip button[data-role="Response residue"] {{background: #087E83; color: white}}
#residue-strip button[data-metapath="selected"] {{background: #be185d; color: white}}
#residue-strip button[data-metapath="partner"] {{background: #087E83; color: white}}
.metapath-selected {{color: #be185d}}
.metapath-partner {{color: #087E83}}
#metapath-controls select {{font: inherit; margin-left: 6px; padding: 4px 8px}}
#metapath-controls p {{margin: 6px 0}}
#residue-strip button[aria-pressed="true"] {{outline: 2px solid #17303B; outline-offset: -2px}}
#residue-strip small {{display: block; font-size: 9px; font-weight: 400}}
#residue-status {{margin: 6px 0}}
#residue-links {{margin-top: 6px; min-height: 24px; max-height: 100px; overflow: auto}}
#residue-links ul {{margin: 3px 0; padding-left: 20px}}
</style>
<section id="residue-picker" aria-label="Protein sequence">
{link_selector}
<strong>Sequence</strong>
<p id="residue-status" aria-live="polite">Select a residue in the sequence or on the structure.</p>
<div id="residue-strip"></div>
{link_panel}
</section>
{viewer_html}
<script>
{picker}
viewer_ready_{viewer.uniqueid}.then(viewer => attachResiduePicker(viewer, {residues}, {link_data}));
</script>
"""


def cluster_residue_readout(pdb, statistics):
    if not statistics:
        return {}
    details = {}
    if path := statistics.get("rmsf"):
        for row in pd.read_csv(CATALOG.parent / path).to_dict("records"):
            label = f"RMSF mean {row['Mean RMSF']:.4f} nm"
            if "upper" in row:
                label += f", SD {row['upper'] - row['Mean RMSF']:.4f} nm"
            details.setdefault(row["x"], []).append(label)
    if path := statistics.get("sasa"):
        for row in pd.read_csv(CATALOG.parent / path).itertuples(index=False):
            label = f"SASA mean {row.acc_average:.2f}%, SD {row.acc_std:.2f}%"
            details.setdefault(row.residue, []).append(label)
    residues = {}
    for line in pdb.splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA" and line[26] == " ":
            residues.setdefault(int(line[22:26]), set()).add(line[21].strip())
    return {
        (next(iter(chains)), position, ""): {"detail": " · ".join(details[position])}
        for position, chains in residues.items() if position in details and len(chains) == 1
    }


def show_cluster_models(models, rmsf_path=None, sasa_path=None, statistics=None):
    labels = [model["label"] for model in models]
    colors = ("#087E83", "#DA6427", "#6658A6", "#9E3864", "#438234")
    selected = st.multiselect("Show representatives", labels, default=labels)
    if not selected:
        return
    profile = None
    if profile_path := rmsf_path or sasa_path:
        if sasa_path:
            index, column = "residue", "acc_average"
            title = "Mean relative side-chain solvent accessibility (%)"
        else:
            index, column = "x", "Mean RMSF"
            title = "Mean RMSF (nm)"
        try:
            values = pd.read_csv(CATALOG.parent / profile_path)
            profile = values.set_index(index)[column].to_dict()
        except (OSError, ValueError, KeyError) as error:
            st.error(f"Could not load {title}: {error}")
            return
        minimum, maximum = min(profile.values()), max(profile.values())
        st.caption("The same replicate-wide residue profile is used for all cluster representatives. "
                   "Gray indicates no unambiguous residue match.")
        legend = pd.DataFrame({"value": np.linspace(minimum, maximum, 101)})
        key = alt.Chart(legend).mark_tick(thickness=3, size=12).encode(
            x=alt.X("value:Q", title=title, scale=alt.Scale(zero=False)),
            color=alt.Color("value:Q", scale=alt.Scale(
                domain=[minimum, (minimum + maximum) / 2, maximum],
                range=["#440154", "#21918c", "#fde725"]), legend=None),
        ).properties(height=18)
        st.altair_chart(key, width="stretch")
    viewer = py3Dmol.view(width="100%", height=480)
    model_index = 0
    sequence_pdb = None
    for index, (model, label) in enumerate(zip(models, labels)):
        if label not in selected:
            continue
        try:
            pdb = (CATALOG.parent / model["path"]).read_text()
        except OSError as error:
            st.error(f"Could not load {label}: {error}")
            continue
        color = colors[index % len(colors)]
        viewer.addModel(pdb, "pdb")
        if sequence_pdb is None:
            sequence_pdb = pdb
        if profile is None:
            viewer.setStyle({"model": model_index}, {"cartoon": {"color": color}})
            st.markdown(f":{('blue', 'orange', 'violet', 'red', 'green')[index % len(colors)]}[**{label}**]")
        else:
            style_model_by_residue(viewer, model_index, pdb, profile, minimum, maximum)
        model_index += 1
    viewer.zoomTo()
    if sequence_pdb is not None:
        try:
            readout = cluster_residue_readout(sequence_pdb, statistics)
        except (OSError, ValueError, KeyError) as error:
            st.warning(f"Could not load residue statistics: {error}")
            readout = {}
        st.iframe(interactive_structure_html(viewer, sequence_pdb, residue_styles=readout),
                  height=670, alt="Aligned cluster representatives and interactive sequence")


def show_stability_movie(analysis):
    try:
        pdb = (CATALOG.parent / analysis["movie_file"]).read_text()
    except OSError as error:
        st.error(f"Could not load stability frames: {error}")
        return
    times = analysis["frame_times_ns"]
    has_initial = times[0] == 0
    sampled_times = times[1:] if has_initial else times
    label = f"{len(sampled_times)} snapshots"
    intervals = np.diff(times) if len(times) > 1 and all(time is not None for time in times) else []
    if len(intervals) and intervals[0] > 0 and np.allclose(intervals, intervals[0]):
        label += f" sampled at equal {intervals[0]:g} ns intervals"
    if has_initial:
        label = "Initial structure at 0 ns, followed by " + label
    st.caption(label + ".")
    viewer = py3Dmol.view(width="100%", height=480)
    if st.checkbox("Play frames", value=True, key="stability_playback"):
        viewer.addModelsAsFrames(pdb, "pdb")
        viewer.setStyle({}, {"cartoon": {"color": "#087E83"}})
        viewer.zoomTo()
        viewer.animate({"loop": "forward", "interval": 220})
    else:
        def frame_label(index):
            time = times[index]
            if index == 0 and has_initial:
                return "Initial structure · 0 ns"
            label = f"Snapshot {index + 1 - int(has_initial)}"
            return f"{label} · {time:g} ns" if time is not None else label

        index = st.select_slider("Frame", options=range(len(times)), format_func=frame_label)
        model = pdb.split("ENDMDL\n")[index]
        viewer.addModel(model + "ENDMDL\n", "pdb")
        viewer.setStyle({}, {"cartoon": {"color": "#087E83"}})
        viewer.zoomTo()
    if st.session_state.get("stability_playback", True):
        st.iframe(viewer.write_html(), height=490, alt="Stability frame cartoon")
    else:
        st.iframe(interactive_structure_html(viewer, model), height=670,
                  alt="Stability frame and interactive sequence")


def show_sasa_profile(path):
    try:
        data = pd.read_csv(CATALOG.parent / path)
    except (OSError, ValueError) as error:
        st.error(f"Could not load solvent accessibility: {error}")
        return
    data["lower"] = data["acc_average"] - data["acc_std"]
    data["upper"] = data["acc_average"] + data["acc_std"]
    domain = [min(0, data["lower"].min()), max(0, data["upper"].max())]
    windows = {}
    for start in range(0, len(data), 20):
        window = data.iloc[start:start + 20]
        label = f"{window.residue.iloc[0]}–{window.residue.iloc[-1]}"
        windows[label] = window
    if len(windows) > 1:
        selected = st.select_slider("Residue window", options=list(windows))
    else:
        selected = next(iter(windows))
    y_label = "Relative side-chain solvent accessibility (%)"
    base = alt.Chart(windows[selected]).encode(
        x=alt.X("residue:O", title="Residue", sort="ascending"),
        tooltip=[alt.Tooltip("residue:O", title="Residue"),
                 alt.Tooltip("acc_average:Q", title="Mean (%)", format=".2f"),
                 alt.Tooltip("acc_std:Q", title="SD (%)", format=".2f")],
    )
    scale = alt.Scale(domain=domain)
    bars = base.mark_bar(color="#087E83").encode(
        y=alt.Y("acc_average:Q", title=y_label, scale=scale),
    )
    error = base.mark_rule(color="#17303B", strokeWidth=1.5).encode(
        y=alt.Y("lower:Q", title=y_label, scale=scale), y2="upper:Q",
    )
    st.altair_chart((bars + error).properties(height=320), width="stretch")
    st.caption("Relative side-chain solvent accessibility was calculated with NACCESS "
               "on trajectory frames sampled every 100 ps.")
    st.caption("Bars show the mean and error bars show ±1 standard deviation. "
               "The y-axis scale is shared across residue windows.")


def show_initial_confidence(analysis):
    try:
        pdb = (CATALOG.parent / analysis["confidence_model"]).read_text()
        data = pd.read_csv(CATALOG.parent / analysis["confidence_file"], keep_default_na=False)
    except (OSError, ValueError) as error:
        st.error(f"Could not load initial structure confidence: {error}")
        return
    levels = (
        (90, "#0053D6", "Very high ≥90"),
        (70, "#65CBF3", "Confident 70–<90"),
        (50, "#FFDB13", "Low 50–<70"),
        (0, "#FF7D45", "Very low <50"),
    )
    st.caption("AlphaFold confidence scores mapped onto the simulation’s initial structure at 0 ns.")
    for column, (_, color, label) in zip(st.columns(len(levels)), levels):
        column.markdown(f'<span style="color:{color}">■</span> {label}', unsafe_allow_html=True)
    st.caption(f"Matched {analysis['matched_residues']} of {analysis['structure_residues']} residues. "
               "Unmatched residues are gray.")
    viewer = py3Dmol.view(width="100%", height=480)
    viewer.addModel(pdb, "pdb")
    viewer.setStyle({}, {"cartoon": {"color": "#999999"}})
    scores = {}
    for chain, resnum, _, score in data.itertuples(index=False, name=None):
        color = next(color for bound, color, _ in levels if score >= bound)
        viewer.setStyle({"chain": chain, "resi": int(resnum)}, {"cartoon": {"color": color}})
        scores[chain, int(resnum)] = score
    viewer.zoomTo()
    st.iframe(interactive_structure_html(viewer, pdb, scores), height=670,
              alt="Initial structure colored by AlphaFold pLDDT")


def show_psn_analysis(analysis):
    try:
        pdb = (CATALOG.parent / analysis["psn_structure"]).read_text()
        variants = json.loads((CATALOG.parent / analysis["psn_file"]).read_text())
    except (OSError, ValueError) as error:
        st.error(f"Could not load PSN response data: {error}")
        return
    mutation = st.selectbox("Mutation", list(variants))
    responses = variants[mutation]
    by_label = {}
    for line in pdb.splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA" and line[26] == " ":
            position = int(line[22:26])
            label = f"{AMINO_ACIDS.get(line[17:20].strip(), 'X')}{position}"
            by_label.setdefault(label, set()).add((line[21].strip(), position, ""))
    roles = {"Response residue": "#087E83", "Mutation site": "#9d174d"}
    highlights = {}
    missing = []
    for label, role in [(label, "Response residue") for label in responses] + [
        (mutation[:-1], "Mutation site")
    ]:
        matches = by_label.get(label, set())
        if len(matches) != 1:
            missing.append(label)
            continue
        key, = matches
        highlights[key] = role
    st.caption(f"{len(responses)} PSN response residues for {mutation}. "
               "Shown on the 0 ns starting structure.")
    st.markdown(" · ".join(f'<span style="color:{color}">■</span> {role}'
                            for role, color in roles.items()), unsafe_allow_html=True)
    if missing:
        st.warning("Could not uniquely map these sites to the structure: " + ", ".join(dict.fromkeys(missing)))
    viewer = py3Dmol.view(width="100%", height=480)
    viewer.addModel(pdb, "pdb")
    viewer.setStyle({}, {"cartoon": {"color": "#a5a8ad"}})
    for (chain, position, _), role in highlights.items():
        color = roles[role]
        style = {"cartoon": {"color": color}}
        if role == "Mutation site":
            style["stick"] = {"color": color, "radius": 0.18}
        viewer.setStyle({"chain": chain, "resi": position}, style)
    viewer.zoomTo()
    st.iframe(interactive_structure_html(viewer, pdb, highlights=highlights), height=670,
              alt="PSN mutation and response residues on the starting structure")


def show_metapath(analysis):
    try:
        pdb = (CATALOG.parent / analysis["psn_structure"]).read_text()
        links = json.loads((CATALOG.parent / analysis["metapath_file"]).read_text())
    except (OSError, ValueError) as error:
        st.error(f"Could not load PSN metapath: {error}")
        return
    threshold = st.slider("Minimum relative recurrency (%)", 0.0, 100.0, 0.0, step=0.1)
    st.caption("Select a residue to show its direct metapath links at the current cutoff.")
    viewer = py3Dmol.view(width="100%", height=480)
    viewer.addModel(pdb, "pdb")
    viewer.setStyle({}, {"cartoon": {"color": "#a5a8ad"}})
    viewer.zoomTo()
    st.iframe(interactive_structure_html(
        viewer, pdb, links={"edges": links, "threshold": threshold},
    ), height=820, alt="PSN metapath links and interactive sequence")


def show_psn_interactions(path):
    try:
        table = pd.read_csv(CATALOG.parent / path, keep_default_na=False)
    except (OSError, ValueError) as error:
        st.error(f"Could not load PSN interactions: {error}")
        return
    endpoint_columns = ("system", "resid", "resname", "group")
    first = table[[f"{name}1" for name in endpoint_columns]].set_axis(endpoint_columns, axis=1)
    second = table[[f"{name}2" for name in endpoint_columns]].set_axis(endpoint_columns, axis=1)
    residues = sorted({row[:3] for endpoints in (first, second)
                       for row in endpoints.itertuples(index=False, name=None)})
    show_system = len({residue[0] for residue in residues}) > 1

    def label(residue):
        system, position, name = residue
        return f"{name} {position} · {system}" if show_system else f"{name} {position}"

    residue = st.selectbox("Residue", residues, format_func=label)
    rows = []
    for left, right, strength in zip(first.itertuples(index=False, name=None),
                                     second.itertuples(index=False, name=None), table["strength"]):
        if left[:3] == residue:
            selected, partner = left, right
        elif right[:3] == residue:
            selected, partner = right, left
        else:
            continue
        rows.append({"Partner": label(partner[:3]), "Selected group": selected[3],
                     "Partner group": partner[3], "Strength": strength})
    data = pd.DataFrame(rows).sort_values(["Strength", "Partner"], ascending=[False, True])
    data["Interaction"] = data["Partner"]
    repeated = data["Partner"].duplicated(keep=False)
    data.loc[repeated, "Interaction"] = data.loc[repeated].apply(
        lambda row: f"{row['Partner']} ({row['Selected group']}–{row['Partner group']})", axis=1,
    )
    duplicate_labels = data["Interaction"].duplicated(keep=False)
    if duplicate_labels.any():
        repeats = data.loc[duplicate_labels, "Interaction"]
        numbers = repeats.groupby(repeats).cumcount() + 1
        data.loc[duplicate_labels, "Interaction"] = repeats + " #" + numbers.astype(str)
    st.caption(f"{len(data)} interactions for {label(residue)}. Bar values are the ACPSN strengths.")
    chart = alt.Chart(data).mark_bar(color="#087E83").encode(
        x=alt.X("Interaction:N", title="Partner residue", sort=data["Interaction"].tolist(),
                axis=alt.Axis(labelAngle=-45, labelOverlap=False)),
        y=alt.Y("Strength:Q", title="Interaction strength"),
        tooltip=["Partner:N", "Selected group:N", "Partner group:N",
                 alt.Tooltip("Strength:Q", format=".3f")],
    ).properties(height=320)
    st.altair_chart(chart, width="stretch")


def node_score_color(value, minimum, maximum):
    if value == 0:
        return "#C2CAD0"
    fraction = (value - minimum) / (maximum - minimum) if maximum > minimum else 0
    stops = np.array([[82, 121, 160], [23, 109, 113], [99, 54, 130]])
    rgb = [round(np.interp(fraction, [0, 0.5, 1], channel)) for channel in stops.T]
    return "#{:02x}{:02x}{:02x}".format(*rgb)


def show_psn_node_metric(analysis):
    try:
        pdb = (CATALOG.parent / analysis["psn_structure"]).read_text()
        data = pd.read_csv(CATALOG.parent / analysis["psn_node_file"], keep_default_na=False)
    except (OSError, ValueError) as error:
        st.error(f"Could not load PSN node scores: {error}")
        return
    metric = analysis["metric"]
    title = "Degree" if metric == "hubs" else metric.capitalize()
    values = sorted(data["value"].unique())
    positive = [value for value in values if value > 0]
    minimum = min(positive, default=0)
    maximum = max(positive, default=0)
    styles = {}
    viewer = py3Dmol.view(width="100%", height=480)
    viewer.setBackgroundColor("#eef2f5")
    viewer.addModel(pdb, "pdb")
    viewer.setStyle({}, {"cartoon": {"color": "#ffffff"}})
    for row in data.itertuples(index=False):
        color = node_score_color(row.value, minimum, maximum)
        styles[row.chain, row.resid, ""] = {
            "detail": f"{title} {row.value:.6g}", "sphere_color": color,
            "sequence_color": color if row.value else "#FFFFFF",
            "sequence_text": "#FFFFFF" if row.value else "#17303B",
        }
        if row.value:
            viewer.setStyle({"chain": row.chain, "resi": int(row.resid)}, {"cartoon": {"color": color}})
    st.caption(f"The sequence and cartoon are colored by {title.lower()}. Select a residue to see "
               "its score and a matching Cα sphere on the 0 ns starting structure.")
    legend_values = values if len(values) <= 5 else sorted({values[0], minimum, (minimum + maximum) / 2, maximum})
    st.markdown(" · ".join(
        f'<span style="color:{node_score_color(value, minimum, maximum) if value else "#FFFFFF"}; '
        f'text-shadow:0 0 1px #17303B">■</span> {title} {value:.4g}'
        for value in legend_values
    ), unsafe_allow_html=True)
    viewer.zoomTo()
    st.iframe(interactive_structure_html(viewer, pdb, residue_styles=styles), height=670,
              alt=f"PSN {title.lower()} sequence and starting structure")


def show_psn_edge_betweenness(analysis):
    try:
        pdb = (CATALOG.parent / analysis["psn_structure"]).read_text()
        edges = json.loads((CATALOG.parent / analysis["psn_edge_file"]).read_text())
    except (OSError, ValueError) as error:
        st.error(f"Could not load PSN edge scores: {error}")
        return
    low, high = min(edge["value"] for edge in edges), max(edge["value"] for edge in edges)
    for edge in edges:
        edge["color"] = node_score_color(edge["value"], low, high)
    st.caption("Select a residue to see its connected edges. Edge colors and thickness encode "
               "edge betweenness, and the list shows each edge’s score.")
    st.markdown(" · ".join(
        f'<span style="color:{node_score_color(value, low, high)}">■</span> {value:.4g}'
        for value in sorted({low, (low + high) / 2, high})
    ), unsafe_allow_html=True)
    viewer = py3Dmol.view(width="100%", height=480)
    viewer.addModel(pdb, "pdb")
    viewer.setStyle({}, {"cartoon": {"color": "#a5a8ad"}})
    viewer.zoomTo()
    st.iframe(interactive_structure_html(viewer, pdb, links={
        "edges": edges, "threshold": low, "score_key": "value", "maximum": high,
        "decimals": 4, "suffix": "",
    }), height=820, alt="PSN edge betweenness")


def show_clustering_metadata(metadata):
    method = " ".join(str(metadata[key]) for key in ("software", "method") if metadata.get(key))
    fields = [method] if method else []
    for key, label, unit in (
        ("rmsd_atom_selection", "RMSD selection", ""),
        ("rmsd_cutoff_nm", "Declared cutoff", " nm"),
        ("mean_pairwise_rmsd_nm", "Mean pairwise RMSD", " nm"),
        ("frame_count", "Sampled frames", ""),
    ):
        if key in metadata:
            fields.append(f"{label} {metadata[key]}{unit}")
    st.caption(" · ".join(fields))
    actual = metadata.get("assignment_count")
    if actual is not None and actual != metadata.get("frame_count", actual):
        st.caption(f"Output check: the assignment file contains {actual:,} sampled frames.")


def show_published_analyses(analyses):
    if len(analyses) > 1:
        labels = [analysis["title"] for analysis in analyses]
        selected_label = st.selectbox("Analysis", labels)
        analyses = [analyses[labels.index(selected_label)]]
    for analysis in analyses:
        with st.container(border=True):
            st.markdown(f"**{analysis['title']}**")
            if analysis["title"].startswith("PSN "):
                st.caption("The protein structure network was built with PyInteraph2 using the acPSN "
                           "method and default parameters.")
            if analysis.get("description"):
                st.write(analysis["description"])
            if clustering := analysis.get("clustering"):
                show_clustering_metadata(clustering)
            if analysis.get("psn_node_file"):
                show_psn_node_metric(analysis)
            if analysis.get("psn_edge_file"):
                show_psn_edge_betweenness(analysis)
            if analysis.get("psn_interactions_file"):
                show_psn_interactions(analysis["psn_interactions_file"])
            if analysis.get("metapath_file"):
                show_metapath(analysis)
            if analysis.get("psn_file"):
                show_psn_analysis(analysis)
            if analysis.get("confidence_file"):
                show_initial_confidence(analysis)
            if analysis.get("sasa_file"):
                show_sasa_profile(analysis["sasa_file"])
            if analysis.get("movie_file"):
                show_stability_movie(analysis)
            if models := analysis.get("models"):
                show_cluster_models(models, analysis.get("rmsf_file"),
                                    analysis.get("sasa_color_file"), analysis.get("residue_statistics"))
            if path := analysis.get("series_file"):
                try:
                    series = pd.read_csv(CATALOG.parent / path)
                except (OSError, ValueError) as error:
                    st.error(f"Could not load plot data: {error}")
                else:
                    names = [name for name in series if name not in {"x", "lower", "upper"}]
                    selected = st.selectbox("Series", names) if len(names) > 1 else names[0]
                    cutoff = analysis.get("cutoff_nm")
                    data = series.rename(columns={selected: "y"})
                    if analysis.get("chart"):
                        show_cluster_plot(data, analysis)
                    else:
                        plot_series(data, analysis["x_label"], analysis["y_label"], cutoff=cutoff)
                    if cutoff is not None:
                        st.caption(f"Dotted line: MDP interaction cutoff ({cutoff:g} nm). "
                                   "Minimum distances should stay above it.")
                    if analysis.get("input_points", 0) > analysis.get("plotted_points", 0):
                        st.caption(f"Preview: {analysis['plotted_points']:,} of "
                                   f"{analysis['input_points']:,} points per series.")
            image = file_url(analysis.get("image", {}))
            if image:
                st.image(image)
            data = file_url(analysis.get("data", {}))
            if data:
                st.link_button("Download analysis data", data)


def show_analyses(replicate, module):
    st.subheader(module)
    key = "quality_control" if module == "Quality control" else "ensemble_analyses"
    published = replicate.get(key, [])
    if published:
        show_published_analyses(published)
        return
    seed = replicate.get("demo_seed")
    if seed is None:
        st.info("No results have been published for this replicate.")
        return

    st.info("Synthetic preview. These values were generated to demonstrate the interface.")
    rng = np.random.default_rng(seed)
    if key == "quality_control":
        time = np.linspace(0, 1000, 251)
        st.markdown("**Backbone RMSD**")
        plot_series(pd.DataFrame({
            "x": time,
            "y": 0.12 + (0.25 + 0.02 * seed) * (1 - np.exp(-time / 130))
            + 0.018 * np.sin(time / 42) + rng.normal(0, 0.009, len(time)),
        }), "Time (ns)", "RMSD (nm)")
    else:
        positions = np.arange(1, 161)
        st.markdown("**Per-residue RMSF**")
        plot_series(pd.DataFrame({
            "x": positions,
            "y": 0.075 + 0.022 * np.sin(positions / 9 + seed) ** 2
            + 0.18 * np.exp(-((positions - 82 - seed * 2) / 11) ** 2)
            + rng.uniform(0, 0.024, len(positions)),
        }), "Demo residue index", "RMSF (nm)")


def show_entry_metadata(entry):
    identifiers, attribution = st.columns(2)
    with identifiers:
        st.markdown("**Protein identifiers**")
        for key, label in (("refseq_id", "RefSeq protein"), ("ensembl_transcript_id", "Ensembl transcript")):
            if value := entry.get(key):
                st.text(f"{label} · {value}")
    with attribution:
        st.markdown("**Curators**")
        for name, metadata in entry.get("curators", {}).items():
            affiliations = metadata.get("affiliation", []) if isinstance(metadata, dict) else []
            info = " · ".join([name, *affiliations])
            st.text(info)
        st.markdown("**Study reference**")
        reference = entry.get("reference")
        if reference == "in_preparation":
            st.text("In preparation")
        elif reference:
            st.text(reference)
        else:
            st.caption("No study reference listed.")
        if doi := entry.get("dataset_doi"):
            st.link_button("Zenodo dataset citation", f"https://doi.org/{doi}")


def show_home():
    st.title("MAVISp Ensemble MD Data")
    st.write(
        "The Cancer Structural Biology group at the Danish Cancer Institute and the Cancer "
        "Systems Biology group at the Department of Health Technology, Technical University "
        "of Denmark, designed this database of molecular dynamics simulations used in "
        "MAVISp ensemble mode. Dr. Elena Papaleo heads both groups."
    )
    st.link_button(
        "Open the MAVISp database at DTU Health Tech",
        "https://services.healthtech.dtu.dk/services/MAVISp-1.0/",
    )
    st.write("Use the menu on the left to browse proteins, view analyses, and download simulations.")
    st.button("Browse simulations", type="primary", on_click=lambda: st.session_state.update(
        app_page="Browse simulations",
    ))
    st.subheader("Data usage and attribution")
    st.markdown(
        "The curated analysis data and Zenodo simulation bundles are licensed under "
        "[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The application and exporter "
        "code are licensed under [GPL-3.0](https://www.gnu.org/licenses/gpl-3.0.html)."
    )
    st.markdown(
        "AlphaFold predictions and pLDDT scores are from the "
        "[AlphaFold Protein Structure Database](https://www.alphafold.com/), developed by "
        "Google DeepMind and EMBL-EBI and released under CC BY 4.0. The viewer maps these "
        "scores onto the simulation starting structure. Cite "
        "[Jumper et al.](https://doi.org/10.1038/s41586-021-03819-2) and "
        "[Varadi et al.](https://doi.org/10.1093/nar/gkab1061) when using these data."
    )
    st.subheader("How to cite")
    st.write(
        "If you use MAVISp trajectories or analysis data in your research, cite the publication "
        "that first reported the simulation, as listed in the protein entry. For some proteins, "
        "the primary reference is the MAVISp publication below."
    )
    st.markdown(
        "Arnaudi M, Utichi M, Degn K, Tiberti M, Beltrame L, Krzesińska K, et al. "
        "MAVISp: A modular structure-based framework for protein variant effects. "
        "*Protein Science*. 2026;35(5):e70548. "
        "[Read the publication](https://onlinelibrary.wiley.com/doi/10.1002/pro.70548)"
    )


def show_sidebar_affiliations():
    with st.sidebar.container(key="sidebar_affiliations", horizontal=True,
                              gap="small", vertical_alignment="center"):
        st.image(str(ROOT / "assets/dtu.png"), width=32, caption="DTU")
        st.image(str(ROOT / "assets/danish-cancer-society.png"), width=88,
                 caption="Danish Cancer Institute")


def main():
    st.set_page_config(
        page_title="MAVISp Ensemble MD Data",
        page_icon="🧬",
        layout="wide",
        initial_sidebar_state="expanded",
    )
    st.html("""
        <style>
        [data-testid="stSidebarUserContent"] > [data-testid="stVerticalBlock"] {
            min-height: calc(100dvh - 7rem);
        }
        [data-testid="stSidebar"] .st-key-sidebar_affiliations,
        [data-testid="stSidebar"] [data-testid="stVerticalBlock"]
          > [data-testid="stLayoutWrapper"]:has(> .st-key-sidebar_affiliations) {
            margin-top: auto;
        }
        </style>
    """)
    st.sidebar.image(str(ROOT / "assets/mavisp.png"), width=176)
    page = st.sidebar.radio("Page", ("Home", "Browse simulations", "Documentation"), key="app_page")
    if page == "Home":
        show_sidebar_affiliations()
        show_home()
        return
    if page == "Documentation":
        show_sidebar_affiliations()
        st.title("Documentation")
        st.markdown((ROOT / "DOCUMENTATION.md").read_text(encoding="utf-8"))
        return
    try:
        entries = json.loads(CATALOG.read_text(encoding="utf-8"))["entries"]
    except (OSError, ValueError, KeyError) as error:
        st.error(f"Could not load the simulation catalog: {error}")
        return
    if not entries:
        st.info("No simulation entries are available.")
        return

    with st.sidebar:
        st.header("Browse simulations")
        protein = st.selectbox("Protein entry", entries, format_func=lambda item: item["id"])
        entry = protein
        construct_id = ""
        if constructs := protein.get("constructs"):
            construct = st.selectbox("Construct", constructs, format_func=lambda item: item["id"],
                                     key=f"construct_{protein['id']}")
            construct_id = construct["id"]
            entry = {**protein, **construct, "id": protein["id"]}
        replicate = st.selectbox(
            "Replicate", entry["replicates"], format_func=lambda item: item["id"],
            key=f"replicate_{entry['id']}_{construct_id}",
        )
        module = st.radio("Module", MODULES)
        if entry.get("mavisp_url"):
            st.link_button("Open MAVISp entry", entry["mavisp_url"])

    show_sidebar_affiliations()

    st.title(entry["id"])
    st.caption(" · ".join(filter(None, ("MAVISp ensemble data", construct_id, replicate["id"]))))
    simulation_length = entry.get("simulation_length", entry.get("reported_length_ns"))
    metrics = st.columns(4)
    for column, (label, value) in zip(metrics, (
        ("UniProt", entry.get("accession")),
        ("Starting structure", entry.get("pdb") or entry.get("structure_source")),
        ("Force field", entry.get("simulation_force_field", entry.get("force_field"))),
        ("Reported simulation length",
         f"{simulation_length:,} ns" if simulation_length else None),
    )):
        column.metric(label, value or "—")
    st.divider()

    if module == "Overview":
        st.subheader("Simulation overview")
        if entry.get("construct"):
            st.write(f"Simulated construct: residues {entry['construct']}")
        st.write("Select a replicate and module to inspect analyses or find the files for reuse.")
        st.dataframe(
            [{"Replicate": run["id"],
              "Simulation files": sum(file_url(asset) is not None
                                      for asset in run.get("files", {}).values()),
              "Published analyses": len(run.get("quality_control", []))
              + len(run.get("ensemble_analyses", []))}
             for run in entry["replicates"]],
            hide_index=True, width="stretch",
        )
        show_entry_metadata(entry)
    elif module == "Simulation files":
        show_downloads(entry, replicate)
    else:
        show_analyses(replicate, module)


if __name__ == "__main__":
    main()
