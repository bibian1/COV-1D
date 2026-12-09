# COV-1D
Simulation of coarsening of snow crystals in a snowpack based on finite kinetics based crystal growth.

Two models can be run (see chapter 4 of the thesis):
- **Model A**: isolated chain, the same diffusion-limited velocity v_D for all pores.
- **Model B**: chain coupled to a mean field, local temperature gradients from a heat flux solver. The strength of the mean field is set by `g`, with total mean-field resistance `g * R_max`, `g` in [g_min, 1] (thesis eq. 5.8).

## Running

Simulations are started from `run.py`:
- `dataset`: the dataset file (`MMT017.json`, `MMT020.json`), which only contains the measured sizes and density.
- `settings`: the run settings (model, N, Niter, alpha distribution, ...).
- the sweeps at the bottom call `run(...)` with the values that change, e.g. `run(model = 'A', alpha_1 = 1e-3)`.

```
python run.py
```

`g` defaults to g_min (eq. 5.7), computed from the initial ice volume fraction of the chain, and is not used by model A. `alpha_2` is only needed for `alpha_distribution = 'binary'`.

`run.py` calls `main.py`, which can also be run directly if all settings are given (see `python main.py --help`). Results are written to `../simulation_output/`, and `delete_simulations.py` removes simulations by id.
