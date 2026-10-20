# One cell of the trap experiment: one food web (one seed), one set of parameters, the warm-up
# phase and the dispersal phase, and the response variables of the paper.
#   include("src/load.jl"); include("run_cell.jl")
#   out = run_cell_pars(merge(BASE_V7, Dict(:alpha2 => 0.5)), 1)

const U0_V5 = 0.02
const TAIL_FRAC_V5 = 0.2
const B_PRESENT_V5 = 1e-6
const EST_FRAC_V5 = 0.1
const TL_PRED_V5 = 3.0
const MAXITERS_V5 = 1e7

const BASE_V5 = Dict{Symbol,Any}(
    :ell0 => 0.0, :gamma0 => 1.0, :kappaW => 0.0, :bD => 0.25,
    :q_hill => 1.2, :x_cost => 1.0, :Z => 10.0, :C => 0.25, :nspecies => 30,
    :t_warmup => 1.0e9, :tsim => 1.0e9, :Tdest => 10.0, :K_factors => (1.0, 1.0, 1.0),
    :mode => :hill1, :alpha2 => 0.0, :xi => 0.0, :mig_threshold => 1e-12, :k2 => 1.0)

const BASE_V7 = merge(BASE_V5, Dict{Symbol,Any}(
    :nspecies => 70, :gamma0 => 1.0, :ell0 => 0.0, :D0 => 1e-7, :xi => 0.0, :alpha2 => 0.0,
    :kappaW => 0.0, :k2 => 1.0, :wd => 1.0, :Tmid => 24.0, :mig_threshold => 1e-16))

function apply_k2!(pars)
    haskey(pars, :k2) || return pars
    Kf = pars[:K_factors]
    pars[:K_factors] = (float(Kf[1]), float(pars[:k2]), float(Kf[3]))
    return pars
end

function build_cell_v5(; seed, Tmid, Tdest, kappaW, nspecies, K_factors, extra...)
    nbridges = 1; nsites = 2 + nbridges
    dist, xP, yP = bridges_generator("serial", nbridges)
    L = landscape(nsites = nsites, dist = dist, xP = xP, yP = yP, species_pool = false)
    L.inv_dist = zeros(size(dist)); L.inv_dist[dist .> 0.0] .= 1e-2 ./ L.dist[dist .> 0.0]
    L.T = 273 .+ [15.0; range(Tmid, stop = Tdest, length = nbridges + 1)]
    rand_K_factor!(L, seed, 1)
    K_factors === nothing || (L.K_factor = collect(Float64, K_factors))
    kwargs = Dict{Symbol,Any}(:nspecies => nspecies, :mig_threshold => 1e-12, :kappaW => kappaW)
    for (key, val) in extra; kwargs[key] = val; end
    p = define_system(L, 100 + seed, -1, kwargs)
    nonbasal = p.W.trophic_level .> 0
    B_init = repeat(ones(nspecies), nsites)
    B_init[Int(nspecies + 1):end] .*= repeat(.!nonbasal, nsites - 1)
    W_init = vcat([fill(L.T[k], nspecies) for k in 1:nsites]...)
    p.init = vcat(B_init, B_init .* W_init); p.L.K_factor = L.K_factor
    return p
end

function ex_ante_v5(p, u, wd; alpha2 = 0.0)
    du = similar(u); update_derivatives!(u, du, p, 0.0)
    nsp, nsites = p.nspecies, p.nsites
    B  = reshape(copy(p.tmp_B), nsp, nsites)
    ef = reshape(copy(p.ell_fear), nsp, nsites)
    eh = reshape(copy(p.ell_hunger), nsp, nsites)
    Wm = reshape(copy(p.tmp_W), nsp, nsites)
    A1 = reshape(copy(p.A_rho1), nsp, nsites)
    xm = reshape(collect(p.aux.x_risk), nsp, nsites)
    Tm = reshape(collect(p.T_tilde), nsp, nsites)
    Qm = reshape(copy(p.Q_minus), nsp, nsites)
    Sm = reshape(copy(p.pred_pressure), nsp, nsites)
    lam = reshape(copy(p.Lambda_observed), nsp, nsites)
    qh = p.W.foodweb_pars.q_hill
    nb = p.W.trophic_level .> 0
    dlam = fill(NaN, nsp); q_inv = fill(NaN, nsp)
    for sp in findall(nb .& (B[:, 1] .> B_PRESENT_V5))
        rho = for_rho(Wm[sp, 1], Tm[sp, 2])
        dh = xm[sp, 2] + rho * A1[sp, 2]
        lh = dh > 0 ? xm[sp, 2] / dh : ELL_NEUTRAL
        lf = ef[sp, 2]
        if FEAR_READER_DENSITY[]
            Qt = Sm[sp, 2] * B[sp, 1]^(qh - 1)
            lf = (Qt + xm[sp, 2]) > 0 ? Qt / (Qt + xm[sp, 2]) : 0.0
        end
        dlam[sp] = wd * (lh - ELL_NEUTRAL) + (1 - wd) * lf - lam[sp, 1]
        q_inv[sp] = rho * A1[sp, 2] - xm[sp, 2] - (qh == 1.0 ? Qm[sp, 2] : 0.0)
    end
    n_attr = count(x -> !isnan(x) && x - alpha2 < 0, dlam)
    n_trap = count(sp -> !isnan(dlam[sp]) && dlam[sp] - alpha2 < 0 && q_inv[sp] < 0, 1:nsp)
    return (n_attracted = n_attr, n_trap = n_trap, dlam = dlam, q_inv = q_inv)
end

function warmup_v5(p, t_warmup; save_points = 500)
    D0_saved = p.D.migration_pars.D0
    Dbasal_saved = copy(p.tmp_D_basal)
    p.D.migration_pars.D0 = 0.0
    p.tmp_D_basal.nzval .= 0.0
    p.tmp_D_nonbasal.nzval .= 0.0
    p.tmp_D.nzval .= 0.0
    sol, p = model_solver([0 float(t_warmup)], p; saveat = float(t_warmup) / save_points,
                          alg = DP5(), maxiters = MAXITERS_V5, extinction_mode = :discrete)
    p.D.migration_pars.D0 = D0_saved
    p.tmp_D_basal.nzval .= Dbasal_saved.nzval
    p.tmp_D .= p.tmp_D_basal
    return copy(sol.u[end]), copy(p.is_extinct), string(sol.retcode), float(sol.t[end])
end

function run_phase2_v5(p, u_warm, is_extinct, tsim; save_points = 500)
    p.is_extinct .= is_extinct
    nsp = p.nspecies
    B_last = u_warm[1:(nsp * p.nsites)]
    if sum(is_extinct) == nsp || sum(is_extinct) == (nsp - p.W.nbasals)
        return p, zeros(0, 0), zeros(0, 0), Float64[], B_last, "NoConsumers", 0.0, nothing
    end
    id_no_extinct = .!is_extinct
    id_init = repeat(id_no_extinct, p.L.nsites + p.L.species_pool)
    if sum(is_extinct) > 0
        p_new = resize_system(p, u_warm)
    else
        p_new = p
        p_new.init = u_warm[repeat(id_init, 2)]
    end
    anchor_lambda_ref!(p_new)
    lure = p_new.D.migration_pars.lure
    exante = ex_ante_v5(p_new, copy(p_new.init), p_new.D.migration_pars.wd;
                        alpha2 = length(lure) >= 2 ? lure[2] : 0.0)
    sol, p_new = model_solver([0 float(tsim)], p_new; saveat = float(tsim) / save_points,
                              alg = DP5(), maxiters = MAXITERS_V5, extinction_mode = :discrete)
    LAST_STATE[] = copy(sol.u[end])
    X = hcat(sol.u...)'
    n = size(X, 2)
    B = X[:, 1:div(n, 2)]; Y = X[:, div(n, 2)+1:end]
    if p.L.species_pool
        B = B[:, 1:end-p_new.nspecies]; Y = Y[:, 1:end-p_new.nspecies]
    end
    Wp = Y ./ (B .+ eps())
    B_prod = zeros(size(B, 1), nsp * p.nsites); B_prod[:, id_init] = B
    W_prod = fill(NaN, size(B, 1), nsp * p.nsites); W_prod[:, id_init] = Wp
    B_prod[B_prod .< 0] .= 0.0
    return p_new, B_prod, W_prod, collect(sol.t), B_last, string(sol.retcode), float(sol.t[end]), exante
end

nanmed_v5(v) = (w = filter(!isnan, v); isempty(w) ? NaN : median(w))

function response_variables(Bm, tl, n_warm)
    nsites = size(Bm, 2)
    nb = tl .> 0
    present = (Bm .> B_PRESENT_V5) .& nb
    src = findall(present[:, 1])
    pred = [m for m in src if tl[m] >= TL_PRED_V5]
    est(site) = [m for m in src if Bm[m, site] > EST_FRAC_V5 * Bm[m, 1]]
    e_bridge, e_dest = est(2), est(nsites)
    r(site, set) = nanmed_v5([Bm[m, site] / Bm[m, 1] for m in set])
    B_src = sum(Bm[nb, 1]); B_bridge = sum(Bm[nb, 2]); B_dest = sum(Bm[nb, nsites]); B_meta = sum(Bm[nb, :])
    alive = vec(any(present, dims = 2))
    return (n_src = length(src), n_bridge = count(present[:, 2]), n_dest = count(present[:, nsites]),
            n_bridge_est = length(e_bridge), n_dest_est = length(e_dest),
            rescued = n_warm > 0 ? length(e_dest) / n_warm : NaN,
            maxTL_dest_est = isempty(e_dest) ? NaN : maximum(tl[e_dest]),
            B_src = B_src, B_bridge = B_bridge, B_dest = B_dest, B_meta = B_meta,
            B_dest_over_src = B_src > 0 ? B_dest / B_src : NaN,
            r_bridge_pred = r(2, pred), r_dest_pred = r(nsites, pred),
            n_gone = n_warm - count(alive .& nb), alive = alive)
end

function run_cell(; seed, wd, ell0, D0, Tmid, gamma0, kappaW, bD, q_hill, x_cost, Z, C,
                  nspecies, t_warmup, tsim, Tdest, K_factors,
                  mode = :hill1, alpha2 = 0.0, k2 = 1.0, xi = 0.0, mig_threshold = 1e-12,
                  u0 = U0_V5, decline_floor = true, flux_area = Inf, transit_mortality = 0.0,
                  fear_reader_density = true, absTol = 1e-9, relTol = 1e-6)
    0.0 <= xi <= 1.0 || error("run_cell: xi must lie in [0, 1], got $xi")
    k2 == K_factors[2] || error("run_cell: k2 = $k2 but K_factors = $K_factors; call apply_k2! first")
    mode in (:hill1, :passive) || error("run_cell: mode must be :hill1 or :passive, got $mode")
    mode === :passive && gamma0 != 1.0 && error("run_cell: :passive requires gamma0 = 1")
    0.0 <= transit_mortality < 1.0 || error("run_cell: transit_mortality must lie in [0, 1), got $transit_mortality")
    flux_area > 0 || error("run_cell: flux_area must be positive (Inf = no threshold), got $flux_area")
    MIGRATION_LAMBDA_MODE[] = :normalised
    CUE_REALIZED[] = true; K_TEMPERATURE[] = true; CUE_OWN_W[] = true
    T_WARMUP[] = t_warmup; WARMUP_ISOLATED[] = true; ANCHOR_REF[] = true
    t0 = time()
    MIGRATION_G_MODE[] = :hill1
    DECLINE_FLOOR[] = true; FLUX_AREA[] = Inf; TRANSIT_MORTALITY[] = 0.0; FEAR_READER_DENSITY[] = true
    p1 = build_cell_v5(; seed = seed, Tmid = Tmid, Tdest = Tdest, kappaW = kappaW,
                       nspecies = nspecies, K_factors = K_factors,
                       x_cost_animals = x_cost, Z = Z, q_hill = q_hill, connectance = C,
                       gamma0 = 1.0, wd = 0.5, ell_0 = 0.0, D0 = 1e-8, bD = bD,
                       u0_diff = U0_V5, u0_level = U0_V5)
    u_warm, is_extinct, rc_warm, t_warm_last = warmup_v5(p1, t_warmup)
    MIGRATION_G_MODE[] = mode
    DECLINE_FLOOR[] = decline_floor; FLUX_AREA[] = float(flux_area)
    TRANSIT_MORTALITY[] = float(transit_mortality); FEAR_READER_DENSITY[] = fear_reader_density
    lure = alpha2 == 0.0 ? Float64[] : [0.0, alpha2, 0.0]
    p = build_cell_v5(; seed = seed, Tmid = Tmid, Tdest = Tdest, kappaW = kappaW,
                      nspecies = nspecies, K_factors = K_factors,
                      x_cost_animals = x_cost, Z = Z, q_hill = q_hill, connectance = C,
                      gamma0 = gamma0, wd = wd, ell_0 = ell0, D0 = D0, bD = bD,
                      u0_diff = u0, u0_level = u0, lure = lure, xi = xi,
                      mig_threshold = mig_threshold, absTol = absTol, relTol = relTol)
    nsp, nsites = p.nspecies, p.nsites
    tl = copy(p.W.trophic_level); Mass = copy(p.W.M); nb = tl .> 0
    p_new, B_prod, W_prod, t_prod, B_last, retcode, t_last, exante =
        run_phase2_v5(p, u_warm, is_extinct, tsim)
    wall = time() - t0
    dead = isempty(t_prod)
    if dead
        Bm = reshape(copy(B_last), nsp, nsites); Wm = fill(NaN, nsp, nsites)
    else
        rows = findall(t_prod .>= t_prod[end] - TAIL_FRAC_V5 * tsim)
        Bm = reshape(vec(mean(B_prod[rows, :], dims = 1)), nsp, nsites)
        Wm = reshape(vec(mean(W_prod[rows, :], dims = 1)), nsp, nsites)
    end
    n_warm = dead ? 0 : count(p_new.W.trophic_level .> 0)
    rv = response_variables(Bm, tl, n_warm)
    src_alive = dead ? Int[] : findall((Bm[:, 1] .> B_PRESENT_V5) .& nb)
    t_arr = fill(NaN, length(src_alive)); t_est = fill(NaN, length(src_alive))
    for (m, sp) in enumerate(src_alive)
        col = (nsites - 1) * nsp + sp
        r = findfirst(B_prod[:, col] .> B_PRESENT_V5);               r === nothing || (t_arr[m] = t_prod[r])
        r = findfirst(B_prod[:, col] .> EST_FRAC_V5 * Bm[sp, 1]);    r === nothing || (t_est[m] = t_prod[r])
    end
    alive1 = .!is_extinct
    dlam0 = fill(NaN, nsp); qinv0 = fill(NaN, nsp)
    if exante !== nothing
        dlam0[alive1] = exante.dlam; qinv0[alive1] = exante.q_inv
    end
    row = (seed = seed, wd = wd, ell0 = ell0, D0 = D0, Tmid = Tmid, gamma0 = gamma0,
           kappaW = kappaW, bD = bD, mode = String(mode), alpha2 = alpha2,
           k2 = float(K_factors[2]), xi = xi, mig_threshold = mig_threshold,
           u0 = u0, decline_floor = decline_floor, flux_area = float(flux_area),
           transit_mortality = float(transit_mortality), fear_reader_density = fear_reader_density,
           absTol = absTol, relTol = relTol,
           n_warm = n_warm, n_src = rv.n_src, n_bridge = rv.n_bridge, n_dest = rv.n_dest,
           n_bridge_est = rv.n_bridge_est, n_dest_est = rv.n_dest_est, rescued = rv.rescued,
           n_gone = rv.n_gone, B_src = rv.B_src, B_bridge = rv.B_bridge, B_dest = rv.B_dest,
           B_meta = rv.B_meta, B_dest_over_src = rv.B_dest_over_src,
           r_bridge_pred = rv.r_bridge_pred, r_dest_pred = rv.r_dest_pred,
           maxTL_dest_est = rv.maxTL_dest_est,
           t_arr_med = nanmed_v5(t_arr), t_est_med = nanmed_v5(t_est), n_never = count(isnan.(t_est)),
           n_attracted_0 = exante === nothing ? -1 : exante.n_attracted,
           n_trap_0 = exante === nothing ? -1 : exante.n_trap,
           n_phase1 = p_new.nspecies, retcode = retcode, retcode_warmup = rc_warm,
           t_last = t_last, t_last_warmup = t_warm_last, wall = wall)
    MIGRATION_G_MODE[] = :hill1
    DECLINE_FLOOR[] = true; FLUX_AREA[] = Inf; TRANSIT_MORTALITY[] = 0.0; FEAR_READER_DENSITY[] = true
    return (row = row, Bm = Bm, Wm = Wm, TL = tl, M = Mass, alive = rv.alive,
            dlam0 = dlam0, qinv0 = qinv0, B = B_prod, t = t_prod, u_warm = u_warm, is_extinct = is_extinct)
end

function run_cell_pars(pars, seed)
    p = apply_k2!(copy(pars))
    return run_cell(; seed = seed, p...)
end
