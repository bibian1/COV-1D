# COV-1D
Simulation of coarsening of snow crystals in a snowpack based on finite kinetics based crystal growth.

Two models can be run (see chapter 4 of the thesis):
- **Model A**: isolated chain, the same diffusion-limited velocity v_D for all pores.
- **Model B**: chain coupled to a mean field, local temperature gradients from a heat flux solver. The strength of the mean field is set by `g`, with total mean-field resistance `g * R_max`, `g` in [g_min, 1] (thesis eq. 5.8).

## Running

```
python main.py --config MMT017.json --model A
python main.py --config MMT017.json --model B --g 1
```

Any value in the config file can be overridden from the command line (see `python main.py --help`). `model` defaults to `B` and `g` to g_min (eq. 5.7), computed from the initial ice volume fraction of the chain.

`run.py` runs a parameter sweep. Results are written to `../simulation_output/`, and `delete_simulations.py` removes simulations by id.
