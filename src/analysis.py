#!/usr/bin/env python3
"""Complete analysis pipeline for the CERN Open Data 2-lepton sample.

The input file contains a ``TTree`` named ``mini`` with one entry per
collision event.  Lepton four-vectors are stored as variable-length
branches and all dimensionful quantities are in MeV.  This script:

* validates the ROOT file and its branches,
* reconstructs event-level dilepton observables in GeV,
* applies a transparent baseline selection and records the cut-flow,
* writes tabular outputs to ``data/processed`` and ``reports/tables``,
* creates publication-style figures in ``reports/figures``,
* generates a markdown summary in ``reports/analysis_summary.md``.

Usage
-----
    python src/analysis.py
    python src/analysis.py --input data/raw/data_A.2lep.root --no-show
"""

from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path

import awkward as ak
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import uproot

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_INPUT = PROJECT_ROOT / "data" / "raw" / "data_A.2lep.root"
DEFAULT_PROCESSED = PROJECT_ROOT / "data" / "processed"
DEFAULT_FIGURES = PROJECT_ROOT / "reports" / "figures"
DEFAULT_TABLES = PROJECT_ROOT / "reports" / "tables"

# Physics constants / working points
MEV_PER_GEV = 1000.0
Z_MASS_WINDOW = (80.0, 100.0)  # GeV
LEAD_PT_CUT = 25.0  # GeV
SUBLEAD_PT_CUT = 20.0  # GeV
MAX_ETA = 2.5
BTAG_WORKING_POINT = 0.7892  # ATLAS MV2c10 70% efficiency working point

# PDG particle IDs
ELECTRON = 11
MUON = 13
PARTICLE_NAMES = {ELECTRON: "Electron", MUON: "Muon"}

REQUIRED_BRANCHES = [
    "runNumber",
    "eventNumber",
    "lep_n",
    "lep_pt",
    "lep_eta",
    "lep_phi",
    "lep_E",
    "lep_charge",
    "lep_type",
    "lep_isTightID",
    "met_et",
    "met_phi",
    "jet_n",
    "jet_pt",
    "jet_MV2c10",
]

sns.set_theme(style="whitegrid", context="notebook")
plt.rcParams.update(
    {
        "figure.dpi": 120,
        "savefig.dpi": 150,
        "axes.titleweight": "bold",
        "figure.autolayout": False,
    }
)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def find_tree(root_file: uproot.ReadOnlyDirectory) -> tuple[str, uproot.TTree]:
    """Return the first TTree in a ROOT file and its key name."""
    for key, classname in root_file.classnames().items():
        if classname == "TTree":
            return key, root_file[key]
    raise ValueError("No TTree found in ROOT file")


def load_events(input_path: Path) -> tuple[uproot.ReadOnlyDirectory, str, uproot.TTree, ak.Array]:
    """Open the ROOT file, validate branches, and load needed arrays."""
    if not input_path.exists():
        raise FileNotFoundError(
            f"Input ROOT file not found: {input_path}\n"
            "Download the CERN Open Data file into data/raw/ first."
        )

    root_file = uproot.open(input_path)
    tree_key, tree = find_tree(root_file)

    missing = [branch for branch in REQUIRED_BRANCHES if branch not in tree.keys()]
    if missing:
        raise ValueError(f"Missing required branches: {missing}")

    arrays = tree.arrays(REQUIRED_BRANCHES, library="ak")
    if len(arrays) == 0:
        raise ValueError("ROOT tree contains zero events")

    return root_file, tree_key, tree, arrays


def check_consistency(arrays: ak.Array, root_file: uproot.ReadOnlyDirectory, tree_key: str) -> dict:
    """Validate basic data integrity and return diagnostics."""
    n_events = len(arrays)
    lep_n = ak.to_numpy(arrays["lep_n"]).astype(int)
    lep_type = arrays["lep_type"]
    lep_charge = arrays["lep_charge"]

    # Number of stored lepton vectors must agree with the lep_n counter.
    stored_lep_counts = ak.to_numpy(ak.num(lep_type, axis=1))
    if not np.array_equal(stored_lep_counts, lep_n):
        mismatches = int(np.sum(stored_lep_counts != lep_n))
        raise ValueError(
            f"lep_n disagrees with vector branch length in {mismatches} events"
        )

    # All events in this skim are expected to have at least two leptons.
    min_leptons = int(lep_n.min())
    if min_leptons < 2:
        raise ValueError(f"Found events with fewer than 2 leptons: min={min_leptons}")

    flat_pt = ak.to_numpy(ak.flatten(arrays["lep_pt"])).astype(float)
    flat_type = ak.to_numpy(ak.flatten(lep_type)).astype(int)
    flat_charge = ak.to_numpy(ak.flatten(lep_charge)).astype(int)

    if not np.all(np.isfinite(flat_pt)):
        raise ValueError("Non-finite values found in lep_pt")
    if not np.all(np.isin(flat_type, [ELECTRON, MUON])):
        raise ValueError(f"Unexpected particle IDs: {np.unique(flat_type)}")
    if not np.all(np.isin(flat_charge, [-1, 1])):
        raise ValueError(f"Unexpected lepton charges: {np.unique(flat_charge)}")

    # Input unit sanity check: lepton pT is in MeV, so the median should be
    # well above 1000 (a GeV interpretation would give values around O(10)).
    median_pt = float(np.median(flat_pt))
    units = "MeV"
    if median_pt < 1000:
        units = "GeV"
    elif median_pt < 1e5:
        units = "MeV"

    return {
        "n_events": int(n_events),
        "n_leptons": int(len(flat_pt)),
        "tree_key": tree_key,
        "num_branches": int(len(root_file[tree_key].keys())),
        "min_leptons_per_event": min_leptons,
        "max_leptons_per_event": int(lep_n.max()),
        "median_lepton_pt_input": median_pt,
        "assumed_input_units": units,
    }


def flatten_leptons(arrays: ak.Array) -> pd.DataFrame:
    """Flatten lepton branches into a lepton-level table in GeV."""
    return pd.DataFrame(
        {
            "lep_pt_gev": ak.to_numpy(ak.flatten(arrays["lep_pt"])).astype(float)
            / MEV_PER_GEV,
            "lep_eta": ak.to_numpy(ak.flatten(arrays["lep_eta"])).astype(float),
            "lep_phi": ak.to_numpy(ak.flatten(arrays["lep_phi"])).astype(float),
            "lep_charge": ak.to_numpy(ak.flatten(arrays["lep_charge"])).astype(int),
            "lep_type": ak.to_numpy(ak.flatten(arrays["lep_type"])).astype(int),
        }
    )


def reconstruct_events(arrays: ak.Array) -> pd.DataFrame:
    """Build an event-level table with two leading leptons and MET/jets."""
    n_events = len(arrays)
    lep_n = ak.to_numpy(arrays["lep_n"]).astype(int)

    # Sort leptons by pT within each event so "leading"/"subleading" are well
    # defined even if a future skim stores them in a different order.
    lep = ak.zip(
        {
            "pt": arrays["lep_pt"],
            "eta": arrays["lep_eta"],
            "phi": arrays["lep_phi"],
            "E": arrays["lep_E"],
            "charge": arrays["lep_charge"],
            "type": arrays["lep_type"],
            "tight": arrays["lep_isTightID"],
        }
    )
    order = ak.argsort(lep["pt"], axis=1, ascending=False)
    lep = lep[order]

    # All events have at least two leptons, so clip/pad to exactly two and
    # convert to plain NumPy arrays for fast event-level arithmetic.
    def first_two(field: str, dtype=float) -> np.ndarray:
        padded = ak.pad_none(lep[field][:, :2], 2, axis=1, clip=True)
        return np.asarray(ak.fill_none(padded, np.nan), dtype=dtype)

    pt = first_two("pt") / MEV_PER_GEV
    eta = first_two("eta")
    phi = first_two("phi")
    energy = first_two("E") / MEV_PER_GEV
    charge = first_two("charge", dtype=np.int64)
    lep_type = first_two("type", dtype=np.int64)
    tight = first_two("tight", dtype=bool)

    # Four-momenta of the two leading leptons
    px = pt * np.cos(phi)
    py = pt * np.sin(phi)
    pz = pt * np.sinh(eta)

    total_E = energy[:, 0] + energy[:, 1]
    total_px = px[:, 0] + px[:, 1]
    total_py = py[:, 0] + py[:, 1]
    total_pz = pz[:, 0] + pz[:, 1]

    m2 = total_E**2 - total_px**2 - total_py**2 - total_pz**2
    mll = np.sqrt(np.maximum(m2, 0.0))
    ptll = np.sqrt(total_px**2 + total_py**2)

    deta = eta[:, 0] - eta[:, 1]
    raw_dphi = phi[:, 0] - phi[:, 1]
    dphi = np.abs((raw_dphi + np.pi) % (2 * np.pi) - np.pi)
    dr = np.sqrt(deta**2 + dphi**2)

    ee = (lep_type[:, 0] == ELECTRON) & (lep_type[:, 1] == ELECTRON)
    mumu = (lep_type[:, 0] == MUON) & (lep_type[:, 1] == MUON)
    emu = ~(ee | mumu)
    channel = np.select([ee, mumu, emu], ["ee", "mumu", "emu"], default="other")

    opposite_sign = (charge[:, 0] * charge[:, 1]) < 0
    same_flavour = ee | mumu
    both_tight = tight[:, 0] & tight[:, 1]
    pt_cut = (pt[:, 0] > LEAD_PT_CUT) & (pt[:, 1] > SUBLEAD_PT_CUT)
    eta_cut = (np.abs(eta[:, 0]) < MAX_ETA) & (np.abs(eta[:, 1]) < MAX_ETA)
    z_window = (mll > Z_MASS_WINDOW[0]) & (mll < Z_MASS_WINDOW[1])

    # Jets: jet_n is the multiplicity counter; branches are variable-length.
    jet_pt = arrays["jet_pt"]
    jet_btag = arrays["jet_MV2c10"]
    leading_jet_pt = ak.fill_none(ak.max(jet_pt, axis=1), np.nan)
    max_btag = ak.fill_none(ak.max(jet_btag, axis=1), np.nan)
    n_btag = ak.sum(jet_btag > BTAG_WORKING_POINT, axis=1)

    return pd.DataFrame(
        {
            "runNumber": ak.to_numpy(arrays["runNumber"]).astype(np.int64),
            "eventNumber": ak.to_numpy(arrays["eventNumber"]).astype(np.int64),
            "lep_n": lep_n,
            "lead_pt": pt[:, 0],
            "sublead_pt": pt[:, 1],
            "lead_eta": eta[:, 0],
            "sublead_eta": eta[:, 1],
            "lead_phi": phi[:, 0],
            "sublead_phi": phi[:, 1],
            "lead_charge": charge[:, 0],
            "sublead_charge": charge[:, 1],
            "lead_type": lep_type[:, 0],
            "sublead_type": lep_type[:, 1],
            "lead_tight": tight[:, 0],
            "sublead_tight": tight[:, 1],
            "mll": mll,
            "ptll": ptll,
            "deta": deta,
            "dphi": dphi,
            "dr": dr,
            "channel": channel,
            "opposite_sign": opposite_sign,
            "same_flavour": same_flavour,
            "both_tight": both_tight,
            "pass_pt_cut": pt_cut,
            "pass_eta_cut": eta_cut,
            "in_z_window": z_window,
            "met_et": ak.to_numpy(arrays["met_et"]).astype(float) / MEV_PER_GEV,
            "met_phi": ak.to_numpy(arrays["met_phi"]).astype(float),
            "jet_n": ak.to_numpy(arrays["jet_n"]).astype(int),
            "leading_jet_pt": np.asarray(leading_jet_pt, dtype=float) / MEV_PER_GEV,
            "max_btag": np.asarray(max_btag, dtype=float),
            "n_btag": np.asarray(n_btag, dtype=np.int64),
        }
    )


def baseline_mask(events: pd.DataFrame) -> pd.Series:
    """Baseline Z -> ll candidate selection (two opposite-sign same-flavour leptons)."""
    return (
        (events["lep_n"] == 2)
        & events["opposite_sign"]
        & events["same_flavour"]
        & events["both_tight"]
        & events["pass_pt_cut"]
        & events["pass_eta_cut"]
        & events["in_z_window"]
    )


def cutflow(events: pd.DataFrame) -> pd.DataFrame:
    """Sequential selection cut-flow."""
    steps = [
        ("All events", pd.Series(True, index=events.index)),
        ("Exactly 2 leptons", events["lep_n"] == 2),
        ("Opposite-sign pair", events["opposite_sign"]),
        ("Same-flavour pair (ee / mumu)", events["same_flavour"]),
        ("Both leptons tight ID", events["both_tight"]),
        (
            f"Leading pT>{LEAD_PT_CUT:g}, subleading pT>{SUBLEAD_PT_CUT:g} GeV",
            events["pass_pt_cut"],
        ),
        (f"|eta|<{MAX_ETA:g} for both leptons", events["pass_eta_cut"]),
        (
            f"{Z_MASS_WINDOW[0]:g}<mll<{Z_MASS_WINDOW[1]:g} GeV",
            events["in_z_window"],
        ),
    ]

    mask = pd.Series(True, index=events.index)
    rows = []
    previous = len(events)
    for label, step_mask in steps:
        mask &= step_mask
        count = int(mask.sum())
        rows.append(
            {
                "step": label,
                "events_passing": count,
                "fraction_of_all": count / len(events),
                "efficiency_vs_previous": count / previous if previous else 0.0,
            }
        )
        previous = count
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
def save_figure(fig: plt.Figure, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def make_figures(
    events: pd.DataFrame,
    leptons: pd.DataFrame,
    cutflow_table: pd.DataFrame,
    figures_dir: Path,
) -> list[Path]:
    """Create and save all analysis figures."""
    figures_dir.mkdir(parents=True, exist_ok=True)
    created: list[Path] = []

    def record(path: Path) -> None:
        created.append(path)

    palette = sns.color_palette("deep")

    # 1. Lepton multiplicity -------------------------------------------------
    mult_counts = events["lep_n"].value_counts().sort_index()
    fig, ax = plt.subplots(figsize=(7, 4.5))
    bars = ax.bar(mult_counts.index.astype(str), mult_counts.values, color=palette[:3])
    ax.set_yscale("log")
    ax.set_title("Lepton Multiplicity per Collision Event")
    ax.set_xlabel("Number of leptons")
    ax.set_ylabel("Number of events (log scale)")
    for bar, value in zip(bars, mult_counts.values):
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            value * 1.15,
            f"{value:,}",
            ha="center",
            va="bottom",
            fontsize=9,
        )
    ax.set_ylim(top=mult_counts.max() * 3)
    path = figures_dir / "lepton_multiplicity.png"
    save_figure(fig, path)
    record(path)

    # 2. Particle type and charge distribution -------------------------------
    type_counts = leptons["lep_type"].map(PARTICLE_NAMES).value_counts()
    charge_counts = leptons["lep_charge"].value_counts().sort_index()
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    sns.barplot(x=type_counts.index, y=type_counts.values, ax=axes[0], hue=type_counts.index, palette="deep", legend=False)
    axes[0].set_title("Reconstructed Lepton Flavour")
    axes[0].set_xlabel("Lepton type")
    axes[0].set_ylabel("Number of leptons")
    for i, value in enumerate(type_counts.values):
        axes[0].text(i, value * 1.01, f"{value:,}", ha="center", va="bottom", fontsize=9)

    charge_labels = charge_counts.index.map({-1: "Negative (-1)", 1: "Positive (+1)"})
    sns.barplot(x=charge_labels, y=charge_counts.values, ax=axes[1], hue=charge_labels, palette="deep", legend=False)
    axes[1].set_title("Reconstructed Lepton Charge")
    axes[1].set_xlabel("Electric charge")
    axes[1].set_ylabel("Number of leptons")
    for i, value in enumerate(charge_counts.values):
        axes[1].text(i, value * 1.01, f"{value:,}", ha="center", va="bottom", fontsize=9)
    fig.tight_layout()
    path = figures_dir / "lepton_flavour_charge.png"
    save_figure(fig, path)
    record(path)

    # 3. Lepton kinematics ---------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(12, 8))
    sns.histplot(events["lead_pt"], bins=60, binrange=(0, 150), ax=axes[0, 0], color=palette[0])
    axes[0, 0].set_title("Leading Lepton $p_T$")
    axes[0, 0].set_xlabel("$p_T$ [GeV]")
    sns.histplot(events["sublead_pt"], bins=60, binrange=(0, 100), ax=axes[0, 1], color=palette[1])
    axes[0, 1].set_title("Subleading Lepton $p_T$")
    axes[0, 1].set_xlabel("$p_T$ [GeV]")
    sns.histplot(events["lead_eta"], bins=60, ax=axes[1, 0], color=palette[2])
    axes[1, 0].set_title("Leading Lepton Pseudorapidity")
    axes[1, 0].set_xlabel("$\\eta$")
    sns.histplot(events["lead_phi"], bins=60, ax=axes[1, 1], color=palette[3])
    axes[1, 1].set_title("Leading Lepton Azimuth")
    axes[1, 1].set_xlabel("$\\phi$ [rad]")
    fig.tight_layout()
    path = figures_dir / "lepton_kinematics.png"
    save_figure(fig, path)
    record(path)

    # 4. Dilepton invariant mass --------------------------------------------
    sf_os = events[events["opposite_sign"] & events["same_flavour"]]
    fig, ax = plt.subplots(figsize=(9, 5))
    sns.histplot(
        sf_os["mll"],
        bins=120,
        binrange=(50, 150),
        ax=ax,
        color=palette[0],
        label="OS same-flavour (all)",
    )
    ax.axvspan(*Z_MASS_WINDOW, color="tab:orange", alpha=0.15, label="Z window (80-100 GeV)")
    ax.axvline(91.2, color="tab:red", linestyle="--", linewidth=1.2, label="Z mass (91.2 GeV)")
    ax.set_yscale("log")
    ax.set_title("Dilepton Invariant Mass")
    ax.set_xlabel("$m_{ll}$ [GeV]")
    ax.set_ylabel("Events (log scale)")
    ax.legend()
    path = figures_dir / "dilepton_mass.png"
    save_figure(fig, path)
    record(path)

    # 5. Dilepton and MET kinematics ----------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(12, 8))
    sns.histplot(sf_os["ptll"], bins=60, binrange=(0, 150), ax=axes[0, 0], color=palette[0])
    axes[0, 0].set_title("Dilepton $p_T$")
    axes[0, 0].set_xlabel("$p_{T,ll}$ [GeV]")
    sns.histplot(sf_os["dr"], bins=60, ax=axes[0, 1], color=palette[1])
    axes[0, 1].set_title("Lepton Angular Separation $\\Delta R$")
    axes[0, 1].set_xlabel("$\\Delta R(l,l)$")
    sns.histplot(sf_os["dphi"], bins=60, ax=axes[1, 0], color=palette[2])
    axes[1, 0].set_title("Lepton Azimuthal Separation $\\Delta\\phi$")
    axes[1, 0].set_xlabel("$|\\Delta\\phi(l,l)|$ [rad]")
    sns.histplot(events["met_et"], bins=60, binrange=(0, 150), ax=axes[1, 1], color=palette[3])
    axes[1, 1].set_title("Missing Transverse Energy")
    axes[1, 1].set_xlabel("$E_T^{miss}$ [GeV]")
    fig.tight_layout()
    path = figures_dir / "dilepton_met_kinematics.png"
    save_figure(fig, path)
    record(path)

    # 6. Event category composition -----------------------------------------
    cat_data = []
    for channel in ["ee", "mumu", "emu"]:
        subset = events[events["channel"] == channel]
        cat_data.append(
            {
                "channel": channel,
                "all": len(subset),
                "opposite_sign": int(subset["opposite_sign"].sum()),
                "baseline": int(baseline_mask(subset).sum()),
            }
        )
    cat_df = pd.DataFrame(cat_data).set_index("channel")
    fig, ax = plt.subplots(figsize=(9, 4.5))
    cat_df.plot(kind="bar", ax=ax, color=[palette[0], palette[1], palette[2]])
    ax.set_yscale("log")
    ax.set_title("Event Composition by Lepton Channel")
    ax.set_xlabel("Channel")
    ax.set_ylabel("Events (log scale)")
    ax.legend(["All", "Opposite-sign", "Baseline selection"])
    ax.tick_params(axis="x", rotation=0)
    fig.tight_layout()
    path = figures_dir / "event_channels.png"
    save_figure(fig, path)
    record(path)

    # 7. Z window by channel ------------------------------------------------
    baseline = events[baseline_mask(events)]
    fig, ax = plt.subplots(figsize=(9, 5))
    for channel, color in [("ee", palette[0]), ("mumu", palette[1])]:
        data = baseline.loc[baseline["channel"] == channel, "mll"]
        sns.histplot(data, bins=50, binrange=Z_MASS_WINDOW, ax=ax, color=color, alpha=0.65, label=channel)
    ax.axvline(91.2, color="tab:red", linestyle="--", linewidth=1.2, label="Z mass")
    ax.set_title("Dilepton Mass in Z Window (Baseline Selection)")
    ax.set_xlabel("$m_{ll}$ [GeV]")
    ax.set_ylabel("Events")
    ax.legend()
    path = figures_dir / "z_mass_by_channel.png"
    save_figure(fig, path)
    record(path)

    # 8. Jet multiplicity and properties ------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
    jet_mult = events["jet_n"].value_counts().sort_index()
    axes[0].bar(jet_mult.index.astype(str), jet_mult.values, color=palette[0])
    axes[0].set_yscale("log")
    axes[0].set_title("Jet Multiplicity")
    axes[0].set_xlabel("Number of jets")
    axes[0].set_ylabel("Events (log scale)")

    jet_pt_values = events["leading_jet_pt"].dropna()
    sns.histplot(jet_pt_values[jet_pt_values < 200], bins=50, ax=axes[1], color=palette[1])
    axes[1].set_title("Leading Jet $p_T$")
    axes[1].set_xlabel("$p_T$ [GeV]")

    sns.histplot(events["met_et"][events["met_et"] < 150], bins=50, ax=axes[2], color=palette[2])
    axes[2].set_title("Missing $E_T$ (Jets/Selection View)")
    axes[2].set_xlabel("$E_T^{miss}$ [GeV]")
    fig.tight_layout()
    path = figures_dir / "jets_met.png"
    save_figure(fig, path)
    record(path)

    # 9. Cut-flow figure -----------------------------------------------------
    fig, ax = plt.subplots(figsize=(10, 5.5))
    y_positions = np.arange(len(cutflow_table))[::-1]
    ax.barh(y_positions, cutflow_table["events_passing"], color=palette[0])
    ax.set_yticks(y_positions)
    ax.set_yticklabels(
        [label if len(label) < 48 else label[:45] + "..." for label in cutflow_table["step"]],
        fontsize=8.5,
    )
    ax.set_xscale("log")
    ax.set_xlabel("Events passing (log scale)")
    ax.set_title("Selection Cut-flow")
    for y, count in zip(y_positions, cutflow_table["events_passing"]):
        ax.text(count * 1.08, y, f"{count:,}", va="center", fontsize=8)
    ax.set_xlim(right=cutflow_table["events_passing"].max() * 8)
    fig.tight_layout()
    path = figures_dir / "selection_cutflow.png"
    save_figure(fig, path)
    record(path)

    return created


# ---------------------------------------------------------------------------
# Tables, report, pipeline
# ---------------------------------------------------------------------------
def write_outputs(
    events: pd.DataFrame,
    leptons: pd.DataFrame,
    cutflow_table: pd.DataFrame,
    diagnostics: dict,
    processed_dir: Path,
    tables_dir: Path,
    figures: list[Path],
    report_path: Path,
) -> dict:
    """Write processed tables, summary statistics, and markdown report."""
    processed_dir.mkdir(parents=True, exist_ok=True)
    tables_dir.mkdir(parents=True, exist_ok=True)

    baseline = events[baseline_mask(events)]
    event_columns = [
        "runNumber",
        "eventNumber",
        "lep_n",
        "lead_pt",
        "sublead_pt",
        "lead_eta",
        "sublead_eta",
        "lead_charge",
        "sublead_charge",
        "lead_type",
        "sublead_type",
        "mll",
        "ptll",
        "dr",
        "dphi",
        "channel",
        "met_et",
        "jet_n",
        "leading_jet_pt",
        "max_btag",
        "n_btag",
    ]
    events.loc[baseline_mask(events), event_columns].to_csv(
        processed_dir / "selected_events.csv", index=False
    )
    events[event_columns].to_csv(processed_dir / "all_events.csv", index=False)
    leptons.to_csv(processed_dir / "leptons.csv", index=False)
    cutflow_table.to_csv(tables_dir / "cutflow.csv", index=False)

    channel_summary = (
        events.assign(baseline=baseline_mask(events))
        .groupby("channel")
        .agg(
            events=("eventNumber", "size"),
            opposite_sign=("opposite_sign", "sum"),
            baseline=("baseline", "sum"),
            mean_mll=("mll", "mean"),
            mean_ptll=("ptll", "mean"),
        )
        .reset_index()
    )
    channel_summary.to_csv(tables_dir / "channel_summary.csv", index=False)

    type_counts = leptons["lep_type"].map(PARTICLE_NAMES).value_counts().to_dict()
    charge_counts = leptons["lep_charge"].value_counts().to_dict()
    multiplicity_counts = events["lep_n"].value_counts().sort_index().to_dict()
    baseline_by_channel = baseline["channel"].value_counts().to_dict()

    stats = {
        "input_file": str(DEFAULT_INPUT.relative_to(PROJECT_ROOT)),
        "total_events": int(len(events)),
        "total_leptons": int(len(leptons)),
        "lepton_flavour_counts": {str(k): int(v) for k, v in type_counts.items()},
        "lepton_charge_counts": {str(k): int(v) for k, v in charge_counts.items()},
        "multiplicity_counts": {str(k): int(v) for k, v in multiplicity_counts.items()},
        "baseline_events": int(len(baseline)),
        "baseline_fraction": float(len(baseline) / len(events)),
        "baseline_by_channel": {str(k): int(v) for k, v in baseline_by_channel.items()},
        "baseline_mean_mll_gev": float(baseline["mll"].mean()),
        "baseline_std_mll_gev": float(baseline["mll"].std()),
        "baseline_mean_ptll_gev": float(baseline["ptll"].mean()),
        "diagnostics": diagnostics,
        "figures": [str(p.relative_to(PROJECT_ROOT)) for p in figures],
        "cutflow": cutflow_table.to_dict(orient="records"),
    }

    with open(tables_dir / "summary_stats.json", "w") as f:
        json.dump(stats, f, indent=2)

    # Markdown summary
    lines = [
        "# CERN Open Data 2-Lepton Analysis Summary",
        "",
        "This report is generated automatically by `src/analysis.py`.",
        "",
        "## Input and data quality",
        "",
        f"- Input file: `{stats['input_file']}`",
        f"- ROOT tree: `{diagnostics['tree_key']}` ({diagnostics['num_branches']} branches)",
        f"- Total events: **{stats['total_events']:,}**",
        f"- Total reconstructed leptons: **{stats['total_leptons']:,}**",
        f"- Events with 2 / 3 / 4 leptons: "
        + " / ".join(
            f"{multiplicity_counts.get(n, 0):,}" for n in [2, 3, 4]
        ),
        f"- Lepton flavour counts: "
        + ", ".join(f"{k}: {v:,}" for k, v in sorted(type_counts.items())),
        f"- Lepton charge counts: "
        + ", ".join(f"{k:+d}: {v:,}" for k, v in sorted(charge_counts.items())),
        f"- Input momentum units inferred as: **{diagnostics['assumed_input_units']}** "
        f"(median lepton pT = {diagnostics['median_lepton_pt_input']:.1f})",
        "",
        "All momentum, energy, and mass quantities are converted to GeV in the",
        "processed tables and figures.",
        "",
        "## Baseline selection",
        "",
        "Baseline Z -> ll candidate selection:",
        "",
        "- exactly two reconstructed leptons,",
        "- opposite electric charge,",
        "- same flavour (`ee` or `mumu`),",
        "- both leptons pass tight ID,",
        f"- leading lepton pT > {LEAD_PT_CUT:g} GeV and subleading pT > {SUBLEAD_PT_CUT:g} GeV,",
        f"- both leptons have |eta| < {MAX_ETA:g},",
        f"- dilepton invariant mass in {Z_MASS_WINDOW[0]:g}-{Z_MASS_WINDOW[1]:g} GeV.",
        "",
        f"**{stats['baseline_events']:,} events** pass the baseline selection "
        f"({stats['baseline_fraction'] * 100:.2f}% of all events).",
        "",
        "### Cut-flow",
        "",
        "| Step | Events passing | Fraction of all | Efficiency vs previous |",
        "|---|---:|---:|---:|",
    ]
    for row in cutflow_table.itertuples(index=False):
        lines.append(
            f"| {row.step} | {row.events_passing:,} | "
            f"{row.fraction_of_all * 100:.2f}% | "
            f"{row.efficiency_vs_previous * 100:.2f}% |"
        )

    lines += [
        "",
        "### Baseline by channel",
        "",
        "| Channel | All events | Opposite sign | Baseline | Mean mll [GeV] | Mean pTll [GeV] |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for row in channel_summary.itertuples(index=False):
        lines.append(
            f"| {row.channel} | {row.events:,} | {int(row.opposite_sign):,} | "
            f"{int(row.baseline):,} | {row.mean_mll:.2f} | {row.mean_ptll:.2f} |"
        )

    lines += [
        "",
        f"In the baseline sample the mean dilepton mass is "
        f"**{stats['baseline_mean_mll_gev']:.2f} +/- {stats['baseline_std_mll_gev']:.2f} GeV** "
        f"and the mean dilepton pT is {stats['baseline_mean_ptll_gev']:.2f} GeV.",
        "",
        "## Generated outputs",
        "",
        "### Figures",
        "",
    ]
    for fig in figures:
        lines.append(f"- `{fig.relative_to(PROJECT_ROOT)}`")
    lines += [
        "",
        "### Tables",
        "",
        "- `reports/tables/cutflow.csv`",
        "- `reports/tables/channel_summary.csv`",
        "- `reports/tables/summary_stats.json`",
        "- `data/processed/all_events.csv`",
        "- `data/processed/selected_events.csv`",
        "- `data/processed/leptons.csv`",
        "",
        "## Notes and limitations",
        "",
        "- This sample is collision data (`mcWeight = 0`, `XSection = 1`, "
        "`SumWeights = 1`), so no Monte Carlo weighting is applied.",
        "- The baseline selection is a simple, reproducible Z-candidate selection; "
        "it does not include full trigger matching, lepton isolation, or "
        "systematic uncertainties.",
        "- Jet b-tagging uses the ATLAS MV2c10 70% working point "
        f"(`MV2c10 > {BTAG_WORKING_POINT}`).",
        "",
    ]
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text("\n".join(lines), encoding="utf-8")
    return stats


def run(
    input_path: Path = DEFAULT_INPUT,
    processed_dir: Path = DEFAULT_PROCESSED,
    figures_dir: Path = DEFAULT_FIGURES,
    tables_dir: Path = DEFAULT_TABLES,
    report_path: Path | None = None,
) -> dict:
    if report_path is None:
        report_path = PROJECT_ROOT / "reports" / "analysis_summary.md"

    print(f"Loading {input_path} ...")
    root_file, tree_key, tree, arrays = load_events(input_path)
    diagnostics = check_consistency(arrays, root_file, tree_key)
    print(
        f"Loaded tree '{tree_key}': {diagnostics['n_events']:,} events, "
        f"{diagnostics['n_leptons']:,} leptons"
    )

    leptons = flatten_leptons(arrays)
    events = reconstruct_events(arrays)
    cutflow_table = cutflow(events)

    print("Creating figures ...")
    figures = make_figures(events, leptons, cutflow_table, figures_dir)
    print("Writing outputs ...")
    stats = write_outputs(
        events,
        leptons,
        cutflow_table,
        diagnostics,
        processed_dir,
        tables_dir,
        figures,
        report_path,
    )
    print(
        f"Done. Baseline events: {stats['baseline_events']:,} / "
        f"{stats['total_events']:,} ({stats['baseline_fraction'] * 100:.2f}%)."
    )
    return stats


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--processed-dir", type=Path, default=DEFAULT_PROCESSED)
    parser.add_argument("--figures-dir", type=Path, default=DEFAULT_FIGURES)
    parser.add_argument("--tables-dir", type=Path, default=DEFAULT_TABLES)
    parser.add_argument(
        "--report",
        type=Path,
        default=PROJECT_ROOT / "reports" / "analysis_summary.md",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    run(
        input_path=args.input,
        processed_dir=args.processed_dir,
        figures_dir=args.figures_dir,
        tables_dir=args.tables_dir,
        report_path=args.report,
    )


if __name__ == "__main__":
    main()
