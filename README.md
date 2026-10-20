# Informed dispersal can turn ecological sinks into barriers to spatial rescue: model code

The metacommunity model of the paper, as run for every result in it, without the cluster
machinery. Three files hold the model, one the cell runner, one a working example.

| file | content |
|---|---|
| `src/general_functions_newpaper_reduced.jl` | niche-model food web, landscape, allometric and thermal coefficients, the anchoring of the reference |
| `src/define_system_newpaper_reduced.jl` | parameter structures, construction of a metacommunity, removal of extinct species |
| `src/functions_optimized_HvsF_reduced.jl` | the right-hand side: demography, the hunger and fear cues, the dispersal rule (Eq. 7 of the paper), thermal adaptation, the solver with its extinction callback |
| `src/load.jl` | loads the packages and the three files |
| `run_cell.jl` | one cell: warm-up phase in isolation, connection, dispersal phase, response variables |
| `mwe.jl` | the reference cell on one seed, with and without a lure, at short horizons |
| `Project.toml`, `Manifest.toml` | the environment of record (Julia 1.10.9, OrdinaryDiffEq 6.101.0, Distributions 0.25.129) |

The Manifest holds the package versions of the production runs. It was resolved on a laptop under
Julia 1.12.4 (its `julia_version` line), and the cluster ran the same package versions under Julia 1.10.9.

Run the example with `julia --project=. mwe.jl` from this folder (instantiate the environment
first: `julia --project=. -e 'using Pkg; Pkg.instantiate()'`). MKL and MKLSparse are the
backends of the production runs; on a machine without them delete the two `using` lines in
`src/load.jl`.

A cell of the paper is `run_cell_pars(pars, seed)` with `pars = merge(BASE_V7, Dict(...))`,
`BASE_V7` being the reference cell (hunger scenario, T_mid = 24 °C, no lure, no passive share,
no adaptation, pool of 70, D_0 = 10⁻⁷, horizons 10⁹ for both phases). The keys are the symbols
of the Methods: `wd`, `Tmid`, `alpha2`, `xi`, `kappaW`, `k2`, `D0`, `gamma0`, `ell0`,
`mig_threshold` (the dispersal cutoff c), `u0`. The row returned carries the response variables
(`rescued`, `n_dest_est`, `n_gone`, `B_src`, `B_meta`, `r_dest_pred`, `t_est_med`, ...) and the
tail-mean biomass matrix `Bm` (species × site). Four switches, all at their production value by
default, reproduce the controls of the Supplementary Information: `decline_floor`,
`flux_area`, `transit_mortality`, `fear_reader_density` (false restores the fear reading used
before the 2026-10-14 correction).

The code here is the production code with every comment and every progress message removed and
the definitions no cell reaches left out; nothing else was changed. `verify_minimal.jl` (in the
repository, `_minimal_build/tools/`) runs three cells on two seeds through this folder and through
the production files and compares the saved biomass matrices bit for bit.

Seeds: the food web of seed s is built from `MersenneTwister(100 + s)`; the random stream depends
on the Julia version, so the webs of the paper are those of Julia 1.10.9.
