# Right-hand side of the model: demography, cues, dispersal, adaptation (production code, comments and logging removed)
function model_solver(tspan,par; saveat=nothing, alg=DP5(), maxiters=1e6, extinction_mode::Symbol=:discrete, jac_sparsity=nothing, extra_callback=nothing)
    so0 = par.solver_options
    so0.conv_streak = 0
    so0.attr_streak = 0
    so0.attr_should_terminate = false
    so0.attr_snapshots_since_reset = 0
    so0.conv_reason = :none
    empty!(so0.attr_buffer_u)
    empty!(so0.attr_buffer_t)
    function model!(du, u, p, t)
        update_variables!(u,par,t)
        update_derivatives!(u, du, par,t)
        so = par.solver_options
        if so.attr_enabled && mod(so.counter, so.attr_check_every) == 0
            check_recurrence!(so, u, t)
        end
        so.counter = 1 + so.counter
    end
    condition1(u, t, integrator) = extinction_events(u, par);
    function affect1!(integrator)
        BP = reshape(par.tmp_B, par.nspecies, par.nsites)
        idx = vec(((sum(BP, dims=2) .- par.solver_options.threshold) .< 0).*(.!par.is_extinct))
        id_tot = repeat(repeat(idx, par.nsites), 2)
        integrator.u[id_tot] .= 0.0;
        par.is_extinct[idx] .= true;
        par.t_extinct[idx] .= integrator.t;
        par.solver_options.conv_streak = 0
        par.solver_options.attr_streak = 0
        par.solver_options.attr_should_terminate = false
        par.solver_options.attr_snapshots_since_reset = 0
        empty!(par.solver_options.attr_buffer_u)
        empty!(par.solver_options.attr_buffer_t)
    end
    function condition2(u, t, integrator)
        so = par.solver_options
        if !so.conv_enabled
            return false
        end
        half = div(length(u), 2)
        @views flat = relative_flatness(u[1:half], integrator.uprev[1:half]) < so.conv_rtol
        so.conv_streak = flat ? so.conv_streak + 1 : 0
        return so.conv_streak >= so.conv_consecutive
    end
    function affect2!(integrator)
        so = par.solver_options
        so.conv_reason = :fixed_point
        terminate!(integrator)
    end
    condition3(u, t, integrator) = par.solver_options.attr_should_terminate
    function affect3!(integrator)
        so = par.solver_options
        so.conv_reason = :periodic_attractor
        terminate!(integrator)
    end
    extinction_mode in (:discrete, :continuous) ||
        error("model_solver: extinction_mode must be :discrete or :continuous, got $(extinction_mode)")
    cb1 = extinction_mode === :continuous ? build_continuous_extinction_callback(par) :
                                            DiscreteCallback(condition1, affect1!)
    cb2 = DiscreteCallback(condition2, affect2!)
    cb3 = DiscreteCallback(condition3, affect3!)
    cb = extra_callback === nothing ? CallbackSet(cb1, cb2, cb3) : CallbackSet(cb1, cb2, cb3, extra_callback)
    ode_f = jac_sparsity === nothing ? model! :
            ODEFunction(model!; jac_prototype = jac_sparsity[1], colorvec = jac_sparsity[2])
    prob = ODEProblem(ode_f, par.init, tspan,callback=cb);
    if saveat === nothing
        sol = solve(prob,alg,
        maxiters=maxiters, reltol=par.solver_options.relTol,
        abstol=par.solver_options.absTol,isoutofdomain = (u,p,t)->any(x->x<0,u))
    else
        sol = solve(prob,alg, saveat=saveat,
        maxiters=maxiters, reltol=par.solver_options.relTol,
        abstol=par.solver_options.absTol,isoutofdomain = (u,p,t)->any(x->x<0,u))
    end
    if !SciMLBase.successful_retcode(sol)
        @warn "ODE solve did not complete: retcode=$(sol.retcode), reached t=$(sol.t[end]) of target t=$(tspan[2]) ($(round(100*sol.t[end]/tspan[2], digits=1))%). naccept=$(sol.stats.naccept), nreject=$(sol.stats.nreject), nf=$(sol.stats.nf)."
    end
    return sol, par
end

const W_DIV_REG = sqrt(floatmin())

function update_variables!(u,p,t)
    s = get_scratch(p, u)
    n = length(u)
    half = div(n,2)
    @views s.tmp_B .= u[1:half]
    @views s.tmp_Y .= u[half+1:end]
    s.tmp_W .= s.tmp_Y ./ (s.tmp_B .+ W_DIV_REG)
    update_sp_B!(s.tmp_sp_B, s.tmp_B, p.aux.sp_ind)
    return s
end

function update_sp_B!(Bsp::SparseVector{T}, B::Vector{T}, sp_ind::SparseVector) where {T}
    if length(Bsp.nzind) != length(sp_ind.nzind)
        resize!(Bsp.nzind, length(sp_ind.nzind))
        resize!(Bsp.nzval, length(sp_ind.nzind))
        copyto!(Bsp.nzind, sp_ind.nzind)
    end
    @inbounds for k in eachindex(Bsp.nzind)
        idx = Bsp.nzind[k]
        Bsp.nzval[k] = B[idx]
    end
end

function build_continuous_extinction_callback(par)
    n_sp = par.nspecies
    nsites = par.nsites
    function ext_condition!(out, u, t, integrator)
        thr = par.solver_options.threshold
        @inbounds for i in 1:n_sp
            if par.is_extinct[i]
                out[i] = 1.0
            else
                s = zero(eltype(u))
                for j in 1:nsites
                    s += u[i + (j - 1) * n_sp]
                end
                out[i] = s - thr
            end
        end
        return nothing
    end
    function ext_affect_neg!(integrator, idx)
        half = div(length(integrator.u), 2)
        @inbounds for j in 1:nsites
            k = idx + (j - 1) * n_sp
            integrator.u[k] = 0.0
            integrator.u[k + half] = 0.0
        end
        par.is_extinct[idx] = true
        par.t_extinct[idx] = integrator.t
        so = par.solver_options
        so.conv_streak = 0
        so.attr_streak = 0
        so.attr_should_terminate = false
        so.attr_snapshots_since_reset = 0
        empty!(so.attr_buffer_u)
        empty!(so.attr_buffer_t)
    end
    return VectorContinuousCallback(ext_condition!, nothing, ext_affect_neg!, n_sp)
end

function extinction_events(u, par)
    BP = reshape(par.tmp_B, par.nspecies, par.nsites)
    value = ((sum(BP, dims=2) .- par.solver_options.threshold) .< 0).*(.!par.is_extinct)
    return any(value)
end

relative_flatness(a, b) = maximum(abs.(a .- b) ./ (abs.(a) .+ floatmin()))

function check_recurrence!(so, u, t)
    half = div(length(u), 2)
    B_now = u[1:half]
    so.attr_snapshots_since_reset += 1
    coverage_now = count(x -> x > so.attr_min_abs, B_now) / length(B_now)
    armed = so.attr_snapshots_since_reset > so.attr_arm_after && coverage_now >= so.attr_min_coverage
    nbuf = length(so.attr_buffer_u)
    found = false
    if armed
        for j in 1:(nbuf - so.attr_min_gap)
            B_j = so.attr_buffer_u[j]
            informative = (B_now .> so.attr_min_abs) .| (B_j .> so.attr_min_abs)
            n_informative = count(informative)
            if n_informative > 0
                d = abs.(B_now .- B_j) ./ (abs.(B_now) .+ floatmin())
                if count(x -> x < so.attr_rtol, @view d[informative]) / n_informative >= so.attr_consensus_frac
                    found = true
                    break
                end
            end
        end
    end
    so.attr_streak = found ? so.attr_streak + 1 : 0
    if so.attr_streak >= so.attr_hits_needed
        so.attr_should_terminate = true
    end
    push!(so.attr_buffer_u, B_now)
    push!(so.attr_buffer_t, t)
    if length(so.attr_buffer_u) > so.attr_history
        popfirst!(so.attr_buffer_u)
        popfirst!(so.attr_buffer_t)
    end
    return nothing
end

function for_rho(w,t_tilde::Float64)
    rho = zero(w)
    if t_tilde <= w
        rho = exp(-(1 - ((t_tilde- 273.15) / (w - 273.15)))^2 / (2/4.1)^2)
    elseif t_tilde <= w + 10.2
        rho = 1 - ((t_tilde-w) / 10.2)^2
    end
    return rho
end

function update_G_sp!(p::params_sparse, s)
    mul!(s.tmp_vnm1,p.aux.alpha,s.tmp_sp_B)
    for i in p.aux.K.nzind
        s.tmp_G[i] = 1 - s.tmp_vnm1[i]/p.aux.K[i]
    end
end

function for_drho(w,t_tilde::Float64)
    dr = zero(w)
    if t_tilde <= w
        tmp = (t_tilde - 273.15) / (w - 273.15)
        dr = -exp(-((1 - tmp)^2 / (2/4.1)^2)) * (4.1^2/2) * (w - t_tilde) * tmp / (w - 273.15)^2
    elseif t_tilde <= w + 10.2
        dr = (2 / 10.2^2) * (t_tilde - w)
    end
    return dr
end

function update_derivatives!(u,du,p,t)
    s = update_variables!(u,p,t)
    s.rho_temp .= for_rho.(s.tmp_W,p.T_tilde)
    s.tmp_Diagonal .= Diagonal(s.rho_temp)
    s.r_hat .= p.aux.r .* s.rho_temp
    p.x_hat .= p.aux.x_risk;
    mul!(s.e_hat,p.aux.e,s.tmp_Diagonal)
    update_G_sp!(p, s)
    qh = p.W.foodweb_pars.q_hill
    if qh == 1.0
        Bq = s.tmp_B
    else
        s.tmp_vnm2 .= max.(s.tmp_B, zero(eltype(s.tmp_B))) .^ qh
        Bq = s.tmp_vnm2
    end
    mul!(s.tmp_Dtilde, p.aux.AHtransp, Bq)
    s.tmp_Dtilde .+= s.tmp_B .* p.aux.C .+ 1.0
    s.tmp_vnm1 .= 1 ./s.tmp_Dtilde
    s.tmp_inv_Dtilde .= Diagonal(s.tmp_vnm1)
    mul!(s.tmp_F_noB,p.aux.A,s.tmp_inv_Dtilde)
    s.tmp_Diagonal .= Diagonal(Bq);
    s.tmp_dsprs1 .= s.tmp_F_noB .* s.e_hat;
    mul!(s.tmp_dsprs2,s.tmp_Diagonal,s.tmp_dsprs1)
    s.tmp_vnm1 .= vec(sum(s.tmp_dsprs2, dims=1)');
    s.Q_plus .= s.r_hat.*s.tmp_G  .- p.x_hat .+ s.tmp_vnm1 ;
    mul!(s.tmp_vnm1', s.tmp_B', s.tmp_F_noB')
    s.pred_pressure .= s.tmp_vnm1
    if qh == 1.0
        s.Q_minus .= s.tmp_vnm1
    else
        s.Q_minus .= s.tmp_vnm1 .* ifelse.(s.tmp_B .> 0, Bq ./ s.tmp_B, zero(eltype(Bq)))
    end
    s.Q .= s.Q_plus .- s.Q_minus
    if p.D.migration_pars.D0 != 0.0
        s.tmp_dsprs1 .= s.tmp_F_noB .* (CUE_REALIZED[] ? s.e_hat : p.aux.e);
        mul!(s.tmp_dsprs2,s.tmp_Diagonal,s.tmp_dsprs1)
        s.tmp_vnm1 .= vec(sum(s.tmp_dsprs2, dims=1)');
        s.Q_resource .= s.tmp_vnm1;
        if CUE_OWN_W[]
            s.tmp_dsprs1 .= s.tmp_F_noB .* p.aux.e
            mul!(s.tmp_dsprs2, s.tmp_Diagonal, s.tmp_dsprs1)
            s.A_rho1 .= vec(sum(s.tmp_dsprs2, dims=1)')
        end
        s.Lambda_hunger .= .-s.Q_resource .+ p.aux.x_risk;
        s.Lambda_fear .= s.Q_minus;
        compute_ell!(p, s)
        if MIGRATION_LAMBDA_MODE[] === :normalised
            wdn = p.D.migration_pars.wd
            s.Lambda_observed .= wdn .* (s.ell_hunger .- ELL_NEUTRAL) .+ (1.0 - wdn) .* s.ell_fear;
        else
            s.Lambda_observed .= p.D.migration_pars.wd .* s.Lambda_hunger .+ (1.0 - p.D.migration_pars.wd) .* s.Lambda_fear;
        end
        s.Q_tilde .= .- s.Lambda_observed;
        pair_differences!(p, s)
        if CUE_OWN_W[] && MIGRATION_LAMBDA_MODE[] === :normalised
            pair_cue_own_W!(p, s)
        end
        isempty(p.D.migration_pars.lure) || add_lure!(p, s)
        fun_g_optimizada!(p, s);
        if p.D.migration_pars.gamma0 !== 1.0
            MIGRATION_G_MODE[] === :passive && error(":passive dispersal is defined for gamma0 = 1 only")
            s.Q_tilde .+=  p.aux.Lambda_perceived;
            fun_f!(p, s)
            fun_D_HvsF!(p, s)
        else
            fun_D_HvsF_Dwd!(p, s)
        end
        s.tmp_D .= p.tmp_D_basal .+ s.tmp_D_nonbasal;
    end
    mul!(s.tmp_matm1,Diagonal(s.tmp_B),s.tmp_D_nonbasal);
    mul!(s.tmp_matm2,Diagonal(s.tmp_B),p.tmp_D_basal);
    if isfinite(FLUX_AREA[])
        flux_threshold!(s.tmp_matm1, p.W.M, p.nspecies, 1.0 / (FLUX_AREA[] * FLUX_TAU))
    end
    sum!(s.del_tmp_inmig,s.tmp_matm1');
    sum!(s.del_tmp_outmig,s.tmp_matm1);
    if TRANSIT_MORTALITY[] > 0.0
        s.del_tmp_inmig .*= (1.0 - TRANSIT_MORTALITY[])
    end
    sum!(s.tmp_vnm1,s.tmp_matm2');
    s.del_tmp_inmig .+= s.tmp_vnm1;
    if p.L.species_pool
        s.tmp_vnm2[end-p.W.nspecies+1:end] .= 0.0
    end
    s.dB .= s.Q .* s.tmp_B
    s.dB .+=  s.del_tmp_inmig .- s.del_tmp_outmig
    if DECLINE_FLOOR[]
        p.tmp_ind .= (s.tmp_B .< 1e-12) .& (s.dB .< 0)
        s.dB[p.tmp_ind] .= -1e-8 .* s.tmp_B[p.tmp_ind]
    end
    mul!(s.tmp_F,Diagonal(Bq),s.tmp_F_noB)
    if p.aux.any_kappaW
        s.drho_temp .= for_drho.(s.tmp_W,p.T_tilde)
        s.tmp_dsprs1 .= s.tmp_F .* p.aux.e
        sum!(reshape(s.tmp_vnm2, 1, :), s.tmp_dsprs1)
        s.phi_W .= s.drho_temp .* (p.aux.r .* s.tmp_G .* (2.0 .* (s.tmp_G .> 0.0) .- 1.0) .+ s.tmp_vnm2) .+ p.aux.OmegaW
        s.tmp_vnm1 .= (s.tmp_W .- p.Ad.adaptation_pars.Wmin) ./ (p.Ad.adaptation_pars.Wmax - p.Ad.adaptation_pars.Wmin)
        d_clamp_v!(s.rho_temp, s.tmp_vnm1, s.phi_W, p.Ad.adaptation_pars.epsilon)
        s.dY .= p.aux.kappaW .* s.rho_temp .* s.phi_W .* s.tmp_B .+ s.tmp_W .* s.dB
    else
        s.dY .= s.dB .* s.tmp_W
    end
    add_mix!(p, s)
    half_n = length(s.dB)
    @views du[1:half_n] .= s.dB
    @views du[half_n+1:end] .= s.dY
end

function d_clamp_v!(dest::AbstractVector{T2}, T::AbstractVector{T2}, dFit::AbstractVector{T2}, epsilon) where {T2}
    @inbounds @simd for i in eachindex(dest)
        t = T[i]
        if dFit[i] > 0
            dest[i] = t <= (1 - epsilon) ? 1.0 : (1.0 - t) / epsilon
        else
            dest[i] = t > epsilon ? 1.0 : t / epsilon
        end
    end
    return dest
end

function fun_f!(s)
    @inbounds @simd for i in eachindex(s.Q_tilde)
        s.tmp_f_hat[i] = s.Q_tilde[i] < 0 ? 1.0 : 0.0
    end
end

function fun_f!(p, s)
    tr = MIGRATION_F_TRACE[]
    tr === nothing || push!(tr, copy(s.Q_tilde))
    mode = MIGRATION_G_MODE[]
    if mode === :heaviside
        return fun_f!(s)
    end
    nsp = p.nspecies
    wfixed = MIGRATION_F_WIDTH[] > 0 ? MIGRATION_F_WIDTH[] : MIGRATION_G_WIDTH[]
    if wfixed <= 0 && MIGRATION_LAMBDA_MODE[] === :normalised
        wfixed = p.D.migration_pars.u0_level
    end
    @inbounds for i in eachindex(s.Q_tilde)
        w = wfixed > 0 ? wfixed : p.D.U0i[mod1(i, nsp)]
        s.tmp_f_hat[i] = migration_g(-s.Q_tilde[i], w, mode)
    end
    return nothing
end

const MIGRATION_G_MODE = Ref(:hill1)

const MIGRATION_G_WIDTH = Ref(0.0)

const MIGRATION_F_WIDTH = Ref(0.0)

const MIGRATION_F_TRACE = Ref{Any}(nothing)

const MIGRATION_LAMBDA_MODE = Ref(:normalised)

const CUE_REALIZED = Ref(false)

const CUE_OWN_W = Ref(false)

const FEAR_READER_DENSITY = Ref(true)

const DECLINE_FLOOR = Ref(true)

const FLUX_AREA = Ref(Inf)

const FLUX_TAU = 1e7

const TRANSIT_MORTALITY = Ref(0.0)

function pair_differences!(p, s)
    A = s.tmp_matm1
    K = p.aux.KL1
    nz = length(K.nzval)
    length(A.colptr) == length(K.colptr) || resize!(A.colptr, length(K.colptr))
    length(A.rowval) == nz || resize!(A.rowval, nz)
    length(A.nzval) == nz || resize!(A.nzval, nz)
    copyto!(A.colptr, K.colptr)
    copyto!(A.rowval, K.rowval)
    Q = s.Q_tilde
    @inbounds for c in 1:size(K, 2)
        qc = Q[c]
        for idx in K.colptr[c]:(K.colptr[c+1] - 1)
            A.nzval[idx] = qc - Q[K.rowval[idx]]
        end
    end
    return nothing
end

function flux_threshold!(F, M, nsp, inv_Atau)
    @inbounds for c in 1:size(F, 2)
        for idx in F.colptr[c]:(F.colptr[c+1] - 1)
            sp = mod1(F.rowval[idx], nsp)
            if F.nzval[idx] < M[sp] * inv_Atau
                F.nzval[idx] = zero(eltype(F.nzval))
            end
        end
    end
    return nothing
end

function pair_cue_own_W!(p, s)
    A = s.tmp_matm1
    wd = p.D.migration_pars.wd
    xr = p.aux.x_risk
    T = p.T_tilde
    reader = FEAR_READER_DENSITY[]
    qh1 = p.W.foodweb_pars.q_hill - 1.0
    B = s.tmp_B
    S = s.pred_pressure
    @inbounds for c in 1:size(A, 2)
        xc = xr[c]; A1c = s.A_rho1[c]; lf_c = s.ell_fear[c]; Sc = S[c]
        for idx in A.colptr[c]:(A.colptr[c+1] - 1)
            r = A.rowval[idx]
            rho_rc = for_rho(s.tmp_W[r], T[c])
            dh = xc + rho_rc * A1c
            lh = dh > 0 ? xc / dh : ELL_NEUTRAL
            if reader
                Br = B[r]
                Qt = Br > 0 ? (qh1 == 0.0 ? Sc : Sc * Br^qh1) : zero(Sc)
                df = Qt + xc
                lf = df > 0 ? Qt / df : zero(Qt)
            else
                lf = lf_c
            end
            A.nzval[idx] = s.Lambda_observed[r] - (wd * (lh - ELL_NEUTRAL) + (1.0 - wd) * lf)
        end
    end
    return nothing
end

const ELL_NEUTRAL = 0.5

function add_lure!(p, s)
    A = s.tmp_matm1
    lure = p.D.migration_pars.lure
    nsp = p.nspecies
    length(lure) == p.nsites || error("add_lure!: lure has $(length(lure)) entries for $(p.nsites) sites")
    @inbounds for c in 1:size(A, 2)
        a = lure[(c - 1) ÷ nsp + 1]
        a == 0.0 && continue
        for idx in A.colptr[c]:(A.colptr[c+1] - 1)
            A.nzval[idx] += a
        end
    end
    return nothing
end

function compute_ell!(p, s)
    xr = p.aux.x_risk
    @inbounds for i in eachindex(s.ell_hunger)
        x = xr[i]
        dh = x + s.Q_resource[i]
        s.ell_hunger[i] = dh > 0 ? x / dh : ELL_NEUTRAL
        df = s.Q_minus[i] + x
        s.ell_fear[i] = df > 0 ? s.Q_minus[i] / df : 0.0
    end
    return nothing
end

function fun_g_optimizada!(s)
    @inbounds @simd for i in eachindex(s.tmp_matm1.nzval)
        if s.tmp_matm1.nzval[i] > 0
            s.tmp_matm1.nzval[i] = 1.0
        else
            s.tmp_matm1.nzval[i] = 0.0
        end
    end
    return nothing
end

function migration_g(x::Real, w::Real, mode::Symbol)
    if mode === :logistic
        z = x / w
        return z >= 0 ? 1.0 / (1.0 + exp(-z)) : (e = exp(z); e / (1.0 + e))
    elseif mode === :hill2
        x <= 0 && return 0.0
        x2 = x * x; w2 = w * w
        return x2 / (x2 + w2)
    elseif mode === :hill4
        x <= 0 && return 0.0
        x4 = (x * x)^2; w4 = (w * w)^2
        return x4 / (x4 + w4)
    elseif mode === :hill1 || mode === :saturating
        x <= 0 && return 0.0
        return x / (x + w)
    elseif mode === :passive
        return 1.0
    else
        return x > 0 ? 1.0 : 0.0
    end
end

const MIGRATION_G_TRACE = Ref{Any}(nothing)

function fun_g_optimizada!(p, s)
    tr = MIGRATION_G_TRACE[]
    pre = tr === nothing ? nothing : copy(s.tmp_matm1)
    mode = MIGRATION_G_MODE[]
    if mode === :heaviside
        fun_g_optimizada!(s)
    else
        A = s.tmp_matm1
        nsp = p.nspecies
        wfixed = MIGRATION_G_WIDTH[]
        @inbounds for col in 1:size(A, 2)
            for idx in A.colptr[col]:(A.colptr[col+1] - 1)
                w = wfixed > 0 ? wfixed : p.D.U0i[mod1(A.rowval[idx], nsp)]
                A.nzval[idx] = migration_g(A.nzval[idx], w, mode)
            end
        end
    end
    tr === nothing || push!(tr, (pre = pre, post = copy(s.tmp_matm1)))
    return nothing
end

function fun_D_HvsF_Dwd!(p, s)
    g_hat = s.tmp_matm1
    ratio = p.aux.Dd_ratio_nonbasal
    D_nb = s.tmp_D_nonbasal
    threshold_val = p.D.migration_pars.mig_threshold
    passive = MIGRATION_G_MODE[] === :passive
    xi = p.D.migration_pars.xi
    if length(D_nb.nzval) != length(ratio.nzval)
        resize!(D_nb.nzval, length(ratio.nzval))
        resize!(D_nb.rowval, length(ratio.rowval))
        if length(D_nb.colptr) != length(ratio.colptr)
            resize!(D_nb.colptr, length(ratio.colptr))
        end
        copyto!(D_nb.colptr, ratio.colptr)
        copyto!(D_nb.rowval, ratio.rowval)
    end
    n = size(ratio, 2)
    @inbounds for col in 1:n
        r_start = ratio.colptr[col]
        r_end = ratio.colptr[col+1] - 1
        if r_start > r_end; continue; end
        gh_idx = g_hat.colptr[col]
        gh_end = g_hat.colptr[col+1] - 1
        for r_idx in r_start:r_end
            row = ratio.rowval[r_idx]
            ratio_val = ratio.nzval[r_idx]
            gh_val = 0.0
            if passive
                gh_val = 1.0
            else
                while gh_idx <= gh_end && g_hat.rowval[gh_idx] < row; gh_idx += 1; end
                if gh_idx <= gh_end && g_hat.rowval[gh_idx] == row; gh_val = g_hat.nzval[gh_idx]; end
            end
            val = ((1.0 - xi) * gh_val + xi) * ratio_val
            D_nb.nzval[r_idx] = abs(val) < threshold_val ? 0.0 : val
        end
    end
    return nothing
end

function fun_D_HvsF!(p, s)
    gamma = p.D.gamma
    g_hat = s.tmp_matm1
    KL1 = p.aux.KL1_min_D_gamma
    dist = p.D.dist_for_migration
    ratio = p.aux.Dd_ratio_nonbasal
    D_nb = s.tmp_D_nonbasal
    f_hat = s.tmp_f_hat
    threshold_val = p.D.migration_pars.mig_threshold
    xi = p.D.migration_pars.xi
    if length(D_nb.nzval) != length(ratio.nzval)
        resize!(D_nb.nzval, length(ratio.nzval))
        resize!(D_nb.rowval, length(ratio.rowval))
        if length(D_nb.colptr) != length(ratio.colptr)
            resize!(D_nb.colptr, length(ratio.colptr))
        end
        copyto!(D_nb.colptr, ratio.colptr)
        copyto!(D_nb.rowval, ratio.rowval)
    end
    n = size(ratio, 2)
    @inbounds for col in 1:n
        r_start = ratio.colptr[col]
        r_end = ratio.colptr[col+1] - 1
        if r_start > r_end; continue; end
        g_idx = gamma.colptr[col]
        g_end = gamma.colptr[col+1] - 1
        gh_idx = g_hat.colptr[col]
        gh_end = g_hat.colptr[col+1] - 1
        k_idx = KL1.colptr[col]
        k_end = KL1.colptr[col+1] - 1
        d_idx = dist.colptr[col]
        d_end = dist.colptr[col+1] - 1
        for r_idx in r_start:r_end
            row = ratio.rowval[r_idx]
            ratio_val = ratio.nzval[r_idx]
            gamma_val = 0.0
            while g_idx <= g_end && gamma.rowval[g_idx] < row; g_idx += 1; end
            if g_idx <= g_end && gamma.rowval[g_idx] == row; gamma_val = gamma.nzval[g_idx]; end
            gh_val = 0.0
            while gh_idx <= gh_end && g_hat.rowval[gh_idx] < row; gh_idx += 1; end
            if gh_idx <= gh_end && g_hat.rowval[gh_idx] == row; gh_val = g_hat.nzval[gh_idx]; end
            k_val = 0.0
            while k_idx <= k_end && KL1.rowval[k_idx] < row; k_idx += 1; end
            if k_idx <= k_end && KL1.rowval[k_idx] == row; k_val = KL1.nzval[k_idx]; end
            d_val = 0.0
            while d_idx <= d_end && dist.rowval[d_idx] < row; d_idx += 1; end
            if d_idx <= d_end && dist.rowval[d_idx] == row; d_val = dist.nzval[d_idx]; end
            val = ((1.0 - xi) * (gamma_val * gh_val + k_val * (f_hat[row] * d_val)) + xi) * ratio_val
            D_nb.nzval[r_idx] = abs(val) < threshold_val ? 0.0 : val
        end
    end
    return nothing
end

function threshold!(A::SparseMatrixCSC, ε)
    if any(A.nzval .< ε)
        A.nzval[A.nzval .< ε] .= 0
    end
    dropzeros!(A)
end

function add_mix!(p, s)
    mul!(s.tmp_matm2,Diagonal(s.tmp_W),s.tmp_D)
    mul!(s.tmp_matm3,s.tmp_D,Diagonal(s.tmp_W))
    s.tmp_matm1 .= s.tmp_matm2 .- s.tmp_matm3
    mul!(s.tmp_vnm1',s.tmp_B',s.tmp_matm1)
    s.dY .+= s.tmp_vnm1
end

function rand_K_factor!(L, j, noise)
    @assert noise >= 0.0
    L.K_factor = 1.0 .+ noise .* rand(MersenneTwister(j),L.nsites + L.species_pool)
    return nothing
end
