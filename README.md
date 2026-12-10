# Compensatory-reserve hypothesis: simulation code

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25067646.svg)](https://doi.org/10.5281/zenodo.25067646)

Code and data for the minimal simulation and sensitivity analysis in:

> Stehberg J, Varela LF, Jorquera RA. Why do psychotropic drugs have specific effects and side effects?
> A compensatory-reserve hypothesis of brain disorders. *Lancet Psychiatry* (submitted).

The simulation is a consistency check of the hypothesis, not evidence for it. It shows which consequences follow
robustly from the postulates and which depend on parameter choices.

## Contents

| Path | What it does | Paper |
|---|---|---|
| `Review_model.py` | The minimal model. Part A: cohort dose–response (patients vs healthy volunteers, side effects in other circuits). Part B: presymptomatic pharmacological probe (AUC vs coupling and noise). Part C: time courses (SSRI with slow feedback desensitization, transient and persistent side effects, single and repeated ketamine). | Numbers in the main text; figures S3 and S4 |
| `Sensitivity_analysis/sensitivity_analysis.py` | Re-implements the three parts with every parameter exposed, then varies them one at a time and jointly (random sampling). Writes the CSV tables and `summary.txt` in its own folder. | Sensitivity paragraph in the main text; figure S5 |
| `figure_data/export_figure_data.py` | Writes one wide-format CSV per figure panel (first column = x, one column per curve). Imports `Review_model.py` and reads the sensitivity CSVs. | All data figures |

The CSV files and `summary.txt` in this repository are the outputs used in the paper. Re-running the scripts
regenerates them.

## Requirements

Python 3.11 and NumPy 2.x (tested with Python 3.11.15 and NumPy 2.4.6). No other packages are needed.

```bash
pip install -r requirements.txt
```

## How to run

From the repository root:

```bash
python Review_model.py
python Sensitivity_analysis/sensitivity_analysis.py
python figure_data/export_figure_data.py
```

Run them in this order: `export_figure_data.py` needs the outputs of the other two. All random draws use fixed seeds
(`default_rng(2026)` for the cohorts and seed 7 for the probe), so results are reproducible.

Expected output of `Review_model.py`:

```
ceiling 0.63875 EC50 pat(sym) 11.0 healthy 60.0
AUC table (rows noise [0, 0.5, 1, 2] cols rho [0, 0.25, 0.5, 0.75, 1.0]
[[0.5  0.65 0.82 0.95 0.99]
 [0.5  0.63 0.77 0.89 0.94]
 [0.51 0.6  0.7  0.79 0.85]
 [0.51 0.56 0.63 0.68 0.73]]
prev onset within 10y among asymptomatic 0.2147 asym frac 0.731
t50 ssri 15.15 pind 6.64 ket falls <0.2 at day 11.35
se transient peak 1.0 at end 0.040 persist end 0.467
ket single max 0.769 rep max 0.886 rep at day 21 0.436
```

(Values are rounded here; the script prints them in full.)

## Notes and limitations

- **Figure 2 is conceptual.** The curves in `figure_data/Fig2*.csv` are illustrative shapes, not model output. The
  script that drew the original version of this figure was not kept, so the curves were regenerated with the same
  form and the same events.
- **Figure S3A bar values are illustrative.** The spare capacities (3, 18, 27, 38, 55, 72 and 95) and the low and
  high doses (12 and 35) were read from the original figure; they do not come from the model.
- **Side effects.** `Review_model.py` uses a hard threshold for side effects (an effect when the dose exceeds the
  circuit's reserve). `sensitivity_analysis.py` uses the same logistic as the therapeutic effect and reports the
  baseline both ways in `summary.txt`.
- **Correlations are computed by hand.** `numpy.corrcoef` crashed in one of our Windows environments, so the
  sensitivity script computes Pearson and Spearman correlations directly.
- Parameters are in arbitrary units. The model is deliberately minimal and is not fitted to data.

## Citation

If you use this code, please cite the paper above and this repository (see `CITATION.cff`; a version DOI will be
added on deposit in Zenodo).

## License

MIT (see `LICENSE`).

## Contact

Jimmy Stehberg, Universidad Andrés Bello, Santiago, Chile: jstehberg@unab.cl
