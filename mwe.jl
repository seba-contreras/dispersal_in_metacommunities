# Minimal working example: the reference cell of the paper on one seed, then the same cell with a
# lure on the bridge. Horizons shortened to 1e8 (production: 1e9 for both phases, about an hour per
# cell on one core); the numbers printed here only show that the pipeline runs.
#   julia --project=. mwe.jl           (MWE_SWEEP=1 also runs a coarse sweep over the lure)
using Pkg
Pkg.activate(@__DIR__)
include(joinpath(@__DIR__, "src", "load.jl"))
include(joinpath(@__DIR__, "run_cell.jl"))
using DelimitedFiles
BLAS.set_num_threads(1)

const DEMO_HORIZON = 1.0e8
const DEMO = merge(BASE_V7, Dict{Symbol,Any}(:wd => 1.0, :Tmid => 24.0, :xi => 0.0, :alpha2 => 0.0, :kappaW => 0.0,
                                             :D0 => 1.0e-7, :nspecies => 70, :t_warmup => DEMO_HORIZON, :tsim => DEMO_HORIZON))

function show_row(label, out)
    r = out.row
    println("\n---- ", label)
    println("  n_warm (consumers alive at the connection)      : ", r.n_warm)
    println("  n_dest_est (established at the destination)     : ", r.n_dest_est)
    println("  rescued fraction                                : ", round(r.rescued, digits = 3))
    println("  species lost (present nowhere at the end)        : ", r.n_gone)
    println("  B_src, B_dest, B_meta                            : ", round(r.B_src, sigdigits = 4), ", ", round(r.B_dest, sigdigits = 4), ", ", round(r.B_meta, sigdigits = 4))
    println("  r_pred on the bridge / at the destination        : ", round(r.r_bridge_pred, sigdigits = 3), " / ", round(r.r_dest_pred, sigdigits = 3))
    println("  t_est (median establishment time)                : ", r.t_est_med)
    println("  attracted to the bridge at the connection        : ", r.n_attracted_0, ", of which sinks: ", r.n_trap_0)
    println("  retcode warm-up / dispersal                      : ", r.retcode_warmup, " / ", r.retcode)
end

out0 = run_cell_pars(DEMO, 1)
show_row("reference cell: hunger, T_mid = 24 C, alpha_2 = 0", out0)
out1 = run_cell_pars(merge(DEMO, Dict{Symbol,Any}(:alpha2 => 0.5)), 1)
show_row("with a lure, alpha_2 = 0.5", out1)
println("\nlure 0 -> 0.5 : rescued ", round(out0.row.rescued, digits = 3), " -> ", round(out1.row.rescued, digits = 3),
        ",  B_src ratio ", round(out1.row.B_src / out0.row.B_src, digits = 3))

function lure_sweep(; seeds = 1:1, alphas = 0.0:0.25:0.75, pars = DEMO, outfile = joinpath(@__DIR__, "sweep_alpha2.csv"))
    header = ["seed" "alpha2" "n_warm" "n_dest_est" "rescued" "n_gone" "B_src" "B_dest" "B_meta" "r_dest_pred" "t_est_med"]
    rows = Matrix{Any}(undef, 0, length(header))
    for seed in seeds, a in alphas
        r = run_cell_pars(merge(pars, Dict{Symbol,Any}(:alpha2 => float(a))), seed).row
        rows = vcat(rows, Any[seed float(a) r.n_warm r.n_dest_est r.rescued r.n_gone r.B_src r.B_dest r.B_meta r.r_dest_pred r.t_est_med])
        println("seed $seed, alpha2 = $a: rescued ", round(r.rescued, digits = 3))
    end
    writedlm(outfile, vcat(header, rows), ',')
    println("wrote ", outfile)
    return outfile
end
get(ENV, "MWE_SWEEP", "0") == "1" && lure_sweep()
nothing
