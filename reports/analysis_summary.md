# CERN Open Data 2-Lepton Analysis Summary

This report is generated automatically by `src/analysis.py`.

## Input and data quality

- Input file: `data/raw/data_A.2lep.root`
- ROOT tree: `mini;1` (81 branches)
- Total events: **668,152**
- Total reconstructed leptons: **1,339,882**
- Events with 2 / 3 / 4 leptons: 664,613 / 3,500 / 39
- Lepton flavour counts: Electron: 684,503, Muon: 655,379
- Lepton charge counts: -1: 668,586, +1: 671,296
- Input momentum units inferred as: **MeV** (median lepton pT = 39053.5)

All momentum, energy, and mass quantities are converted to GeV in the
processed tables and figures.

## Baseline selection

Baseline Z -> ll candidate selection:

- exactly two reconstructed leptons,
- opposite electric charge,
- same flavour (`ee` or `mumu`),
- both leptons pass tight ID,
- leading lepton pT > 25 GeV and subleading pT > 20 GeV,
- both leptons have |eta| < 2.5,
- dilepton invariant mass in 80-100 GeV.

**393,869 events** pass the baseline selection (58.95% of all events).

### Cut-flow

| Step | Events passing | Fraction of all | Efficiency vs previous |
|---|---:|---:|---:|
| All events | 668,152 | 100.00% | 100.00% |
| Exactly 2 leptons | 664,613 | 99.47% | 99.47% |
| Opposite-sign pair | 639,617 | 95.73% | 96.24% |
| Same-flavour pair (ee / mumu) | 613,341 | 91.80% | 95.89% |
| Both leptons tight ID | 508,514 | 76.11% | 82.91% |
| Leading pT>25, subleading pT>20 GeV | 452,687 | 67.75% | 89.02% |
| |eta|<2.5 for both leptons | 452,687 | 67.75% | 100.00% |
| 80<mll<100 GeV | 393,869 | 58.95% | 87.01% |

### Baseline by channel

| Channel | All events | Opposite sign | Baseline | Mean mll [GeV] | Mean pTll [GeV] |
|---|---:|---:|---:|---:|---:|
| ee | 322,148 | 311,197 | 184,389 | 83.54 | 27.22 |
| emu | 38,166 | 26,722 | 0 | 68.27 | 57.13 |
| mumu | 307,838 | 304,759 | 209,480 | 87.22 | 24.94 |

In the baseline sample the mean dilepton mass is **90.30 +/- 3.47 GeV** and the mean dilepton pT is 21.93 GeV.

## Generated outputs

### Figures

- `reports/figures/lepton_multiplicity.png`
- `reports/figures/lepton_flavour_charge.png`
- `reports/figures/lepton_kinematics.png`
- `reports/figures/dilepton_mass.png`
- `reports/figures/dilepton_met_kinematics.png`
- `reports/figures/event_channels.png`
- `reports/figures/z_mass_by_channel.png`
- `reports/figures/jets_met.png`
- `reports/figures/selection_cutflow.png`

### Tables

- `reports/tables/cutflow.csv`
- `reports/tables/channel_summary.csv`
- `reports/tables/summary_stats.json`
- `data/processed/all_events.csv`
- `data/processed/selected_events.csv`
- `data/processed/leptons.csv`

## Notes and limitations

- This sample is collision data (`mcWeight = 0`, `XSection = 1`, `SumWeights = 1`), so no Monte Carlo weighting is applied.
- The baseline selection is a simple, reproducible Z-candidate selection; it does not include full trigger matching, lepton isolation, or systematic uncertainties.
- Jet b-tagging uses the ATLAS MV2c10 70% working point (`MV2c10 > 0.7892`).
