# INAES

Run iterative neural-accelerated evolutionary strategy (INAES) for a mechanical metamaterial at one or more nominal strain rates. The Jupyter notebook drives the complete workflow. Python trains the surrogate and searches for optimal geometries. MATLAB evaluates their stress–strain responses.

## Associated publication

If you use INAES in your research, please cite the accompanying paper.

Yiyuan Sun, Kyungmi Na, Ethan Koh, Jai Gandhi, Weiting Qian, and Bolei Deng (2026).
[Inverse design of energy-absorbing metamaterials using an iterative neural-accelerated evolution strategy](https://doi.org/10.1016/j.eml.2026.102556).
*Extreme Mechanics Letters*, article 102556.

## Running locally

Use Python 3.11 and a licensed local MATLAB installation. From a Python environment in this folder, run:

```sh
python -m pip install -r requirements.txt
python -m jupyterlab INAES.ipynb
```

Set `MATLAB` in the first code cell to the MATLAB executable if it is outside your PATH. On macOS, for example, use `/Applications/MATLAB_R2024b.app/bin/matlab`. Run the notebook cells in order. Each run writes its results in a new directory under `runs/`. The defaults simulate 100 random geometries per rate. Each outer iteration runs 15 ES generations at each rate, retains 50 candidates per rate, validates every candidate sequentially, and retrains once on the accumulated training cases.

- Set `RATES = [0.025]` for a single-rate INAES. A list with multiple rates trains a shared network using loading rate and geometry as inputs. Rates are in inverse seconds.

**Example: transfer after 50 outer iterations.** Run the shared multi-rate example first and copy the results directory printed by the notebook. Then edit the first code cell, replacing `inaes-XXXX` with the actual run folder:

```python
RATES = [0.100]
TRANSFER_FROM = "runs/inaes-XXXX/iteration-050"
OUTER_ITERATIONS = 1
```

Run all cells again. With the default ES settings, the saved network searches at a loading duration of 2.5 s and proposes 50 geometries before seeing any simulations at the new rate. MATLAB then evaluates those geometries sequentially. The first transfer batch's `iteration-001/validated.npz` records both the original network predictions (`eta_nn`) and their simulated efficiencies (`eta_dm`). The subsequent fit uses the saved simulation data together with the new evaluations. Increase `OUTER_ITERATIONS` to continue searching with the updated network. Each transfer run writes to its own results directory.

## Model and results

The MATLAB solver uses 25% prescribed strain. The first input column is the physical loading duration in seconds. The remaining 20 columns encode the geometry. Output curves use the solver's original signs and normalization. The ES objective is squared deviation from unit efficiency plus the geometry penalty for a short edge or a small interior angle. The first search applies the original diversity filter.

Each iteration saves the proposed designs, predicted and validated efficiencies, and stress–strain arrays in `validated.npz`. Row order follows the specified loading rates. The cumulative validated cases and fitted network are saved in `data.npz` and `model.h5`. Individual MATLAB case files and the solver log are kept in the corresponding batch folder. The random seed is configurable. New optimization runs can select different geometries from the published trials.
