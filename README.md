# Particle Collision Data Analysis using CERN Open Data

End-to-end analysis of a CERN Open Data 2-lepton collision sample using
Python, `uproot`, `awkward`, `numpy`, `pandas`, `matplotlib`, and `seaborn`.

The project inspects the ROOT file, reconstructs lepton and dilepton
observables, applies a reproducible Z -> ll candidate selection, and produces
figures, tables, and a written summary.

## Dataset

- Input: `data/raw/data_A.2lep.root` (not tracked in git because of its size)
- ROOT tree: `mini` (668,152 events, 81 branches)
- Content: proton-proton collision events with reconstructed leptons
  (electrons, PDG ID 11; muons, PDG ID 13), jets, and missing transverse energy
- Units in the ROOT file: momenta, energies, and masses are stored in **MeV**;
  the analysis converts them to **GeV**

To reproduce from scratch, download the CERN Open Data ROOT file and place it
at `data/raw/data_A.2lep.root`.

## Setup

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

The original environment used `.venv-1`; either environment works if the
packages in `requirements.txt` are installed.

## Reproduce the full analysis

Run from the project root:

```bash
python src/analysis.py
```

Optional arguments:

```bash
python src/analysis.py --help
python src/analysis.py --input data/raw/data_A.2lep.root
```

This generates:

- `reports/analysis_summary.md` - full analysis summary and cut-flow
- `reports/tables/cutflow.csv` - selection cut-flow table
- `reports/tables/channel_summary.csv` - event counts by lepton channel
- `reports/tables/summary_stats.json` - machine-readable summary statistics
- `reports/figures/*.png` - nine analysis figures
- `data/processed/*.csv` - event-level and lepton-level processed datasets

### Notebooks

The notebooks are self-contained and already executed with saved outputs:

- `notebooks/inspect_rf.ipynb` - inspects the ROOT file, validates branch
  consistency, and plots lepton multiplicity
- `notebooks/particle_type_analysis.ipynb` - analyses lepton flavour, charge,
  and event-level pair channels
- `notebooks/full_analysis.ipynb` - runs the full pipeline and displays the
  key results

To re-run a notebook:

```bash
jupyter nbconvert --to notebook --execute --inplace notebooks/inspect_rf.ipynb
```

## Baseline selection

The baseline Z -> ll selection requires:

1. exactly two reconstructed leptons,
2. opposite electric charge,
3. same flavour (`ee` or `mumu`),
4. both leptons pass tight identification,
5. leading lepton `pT > 25 GeV` and subleading lepton `pT > 20 GeV`,
6. both leptons have `|eta| < 2.5`,
7. dilepton invariant mass `80 < m_ll < 100 GeV`.

## Key results

- **668,152** collision events and **1,339,882** reconstructed leptons
- Lepton multiplicity: 664,613 two-lepton, 3,500 three-lepton, and 39
  four-lepton events
- Flavours: 684,503 electrons and 655,379 muons
- Charges: 671,296 positive and 668,586 negative leptons
- **393,869 events (58.95%)** pass the baseline Z-candidate selection
  - `ee`: 184,389 events
  - `mumu`: 209,480 events
- Mean dilepton mass in the baseline sample: **90.30 +/- 3.47 GeV**
- Mean dilepton `pT`: **21.93 GeV**

## Repository structure

```text
.
├── data/
│   ├── raw/                 # input ROOT file (git-ignored)
│   └── processed/           # generated CSV tables (git-ignored)
├── notebooks/               # exploratory and full-analysis notebooks
├── reports/
│   ├── analysis_summary.md  # generated report
│   ├── figures/             # generated PNG figures
│   └── tables/              # generated CSV/JSON summaries
├── src/
│   └── analysis.py          # complete analysis pipeline
├── requirements.txt
└── README.md
```

## Notes and limitations

- This is collision data (`mcWeight = 0`, `XSection = 1`, `SumWeights = 1`),
  so no Monte Carlo event weighting is applied.
- The selection is a transparent baseline for educational/exploratory analysis
  and does not include full trigger matching, lepton isolation, or systematic
  uncertainties.
- Jet b-tagging in the summary uses the ATLAS MV2c10 70% working point
  (`MV2c10 > 0.7892`).
