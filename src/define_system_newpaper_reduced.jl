# Parameter structures and the construction of a metacommunity (production code, comments and logging removed)
Base.@kwdef mutable struct foodweb_pars
    seed_number::Int64 = 3
    rng_seed::MersenneTwister = MersenneTwister(seed_number);
    nspecies::Int64 = 20 ;
    nlinks::Int64  = 100;
    temperature::Float64 = 0.25 ;
    connectance::Float64 = 0.25 ;
    efficiency_on_plant::Float64  = 0.545 ;
    efficiency_on_animal::Float64 = 0.906 ;
    m0::Float64 = 1e-3 ;
    Z::Float64  = 10 ;
    r0::Float64 = exp(-15.68) ;
    x0::Float64 = exp(-16.54) ;
    a0::Float64 = exp(-13.1)  ;
    h0::Float64 = exp(9.66)   ;
    K0::Float64 = 40 ;
    br::Float64 = -0.25 ;
    bx::Float64 = -0.31 ;
    ba::Float64 =  0.25 ;
    bh::Float64 = -0.45 ;
    bK::Float64 =  0.28 ;
    ca::Float64 =  -0.8 ;
    ch::Float64 =  0.47 ;
    c0::Float64 =  0.8 ;
    Er::Float64 = -0.84 ;
    Ex::Float64 = -0.69 ;
    Ea::Float64 = -0.38 ;
    Eh::Float64 =  0.26 ;
    EK::Float64 =  0.71 ;
    Ec::Float64 = -0.65 ;
    T0::Float64 = 293 ;
    x_cost_animals::Float64 =  2 ;
    q_hill::Float64 = 1.0 ;
    x_cost_basals::Float64 =  0.5;
    omega::Float64   = 0.1 ;
end

Base.@kwdef mutable struct foodweb
    foodweb_pars::foodweb_pars = foodweb_pars()
    nspecies::Int64 = foodweb_pars.nspecies ;
    nbasals::Int64 = foodweb_pars.nspecies ;
    adjacency::Matrix{Float64} = zeros(nspecies,nspecies) ;
    trophic_level::Vector{Float64} = zeros(nspecies) ;
    coherence::Float64 = 0.2 ;
    M::Vector{Float64} = zeros(nspecies);
    A::Matrix{Float64} = zeros(nspecies,nspecies);
    H::Matrix{Float64} = zeros(nspecies,nspecies);
    C::Vector{Float64} = zeros(nspecies);
    r::Vector{Float64} = zeros(nspecies);
    alpha::Matrix{Float64} = zeros(nspecies,nspecies);
    K::Vector{Float64} = zeros(nspecies);
    x::Vector{Float64} = zeros(nspecies);
    e::Matrix{Float64} = zeros(nspecies,nspecies);
end

const K_TEMPERATURE = Ref(false)

Base.@kwdef mutable struct migration_pars
    bD::Float64 = 0.25 ;
    bL::Float64 = -0.25 ;
    D0::Float64 = 1e-8 ;
    Q0_scalar::Float64 = 1e-8 ;
    U0_scalar::Float64 = 1e-8 ;
    gamma0::Float64 = 0.5 ;
    b_gamma::Float64 = 0.5 ;
    mig_threshold::Float64 = 1e-8;
    wd::Float64 = 1.0 ;
    wi::Float64 = 1.0 ;
    L0::Float64 = -1e-8 ;
    ell_0::Float64 = 0.0 ;
    u0_diff::Float64 = 0.02 ;
    u0_level::Float64 = 1.0 ;
    d0::Float64 = floatmax();
    M0::Float64 = floatmin();
    lure::Vector{Float64} = Float64[] ;
    xi::Float64 = 0.0 ;
end

Base.@kwdef mutable struct migration
    L::landscape = landscape()
    foodweb_pars::foodweb_pars = foodweb_pars()
    migration_pars::migration_pars = migration_pars()
    Di_max::Vector{Float64} = zeros(foodweb_pars.nspecies) ;
    Di_max_basal::Vector{Float64} = zeros(foodweb_pars.nspecies) ;
    Di_max_nonbasal::Vector{Float64} = zeros(foodweb_pars.nspecies) ;
    Lambda_perceived_max::Vector{Float64} = zeros(foodweb_pars.nspecies) ;
    Q0i::Vector{Float64} = zeros(foodweb_pars.nspecies);
    U0i::Vector{Float64} = zeros(foodweb_pars.nspecies);
    gamma::SparseMatrixCSC{Float64,Int64} = spzeros(foodweb_pars.nspecies * L.nsites,foodweb_pars.nspecies * L.nsites) ;
    dist_for_migration::SparseMatrixCSC{Float64,Int64} = copy(gamma) ;
end

Base.@kwdef mutable struct adaptation_pars
    p::Float64 = 0.5 ;
    OmegaW::Float64 = 0 ;
    kappaW::Float64 = 10.0;
    Wmin::Float64 = 273 ;
    Wmax::Float64 = 313 ;
    epsilon::Float64 = 0.1 ;
end

Base.@kwdef mutable struct adaptation
    adaptation_pars::adaptation_pars = adaptation_pars()
    foodweb_pars::foodweb_pars = foodweb_pars()
    prio::Vector{Float64} = zeros(foodweb_pars.nspecies) ;
    OmegaW::Vector{Float64} = zeros(foodweb_pars.nspecies) ;
    kappaW::Vector{Float64} = zeros(foodweb_pars.nspecies) ;
end

Base.@kwdef mutable struct solver_options
    counter::Float64 = 1.0 ;
    mod::Float64 = 1e4 ;
    absTol::Float64 = 1e-12 ;
    relTol::Float64 = 1e-10 ;
    threshold::Float64 = 1e-4 ;
    t_steady::Float64 = 1e8;
    conv_enabled::Bool = false ;
    conv_rtol::Float64 = 1e-8 ;
    conv_consecutive::Int64 = 20 ;
    conv_streak::Int64 = 0 ;
    conv_reason::Symbol = :none ;
    attr_enabled::Bool = false ;
    attr_check_every::Float64 = 1e5 ;
    attr_rtol::Float64 = 1e-6 ;
    attr_consensus_frac::Float64 = 0.9 ;
    attr_min_abs::Float64 = 1e-4 ;
    attr_min_coverage::Float64 = 0.8 ;
    attr_history::Int64 = 20 ;
    attr_min_gap::Int64 = 3 ;
    attr_hits_needed::Int64 = 3 ;
    attr_arm_after::Int64 = 50 ;
    attr_snapshots_since_reset::Int64 = 0 ;
    attr_streak::Int64 = 0 ;
    attr_should_terminate::Bool = false ;
    attr_buffer_t::Vector{Float64} = Float64[] ;
    attr_buffer_u::Vector{Vector{Float64}} = Vector{Float64}[] ;
end

Base.@kwdef mutable struct aux_vars
    nspecies::Int64 = 20 ;
    nsites::Int64 = 1 ;
    inv_dist::SparseMatrixCSC{Float64,Int64} = spzeros(nspecies * nsites,nspecies * nsites) ;
    KL1::SparseMatrixCSC{Float64,Int64} = copy(inv_dist) ;
    Tr::SparseMatrixCSC{Float64,Int64} = copy(inv_dist) ;
    A::SparseMatrixCSC{Float64,Int64}  = copy(inv_dist) ;
    H::SparseMatrixCSC{Float64,Int64}  = copy(inv_dist) ;
    AH::SparseMatrixCSC{Float64,Int64}  = copy(inv_dist) ;
    AHtransp = copy(AH)
    A2H::SparseMatrixCSC{Float64,Int64} = copy(inv_dist)
    C::SparseVector{Float64,Int64}  = spzeros(nspecies * nsites) ;
    alpha::SparseMatrixCSC{Float64,Int64} = copy(inv_dist) ;
    e::SparseMatrixCSC{Float64,Int64}  = copy(inv_dist)  ;
    r_min::SparseVector{Float64,Int64} = copy(C) ;
    r::SparseVector{Float64,Int64} = copy(C) ;
    K::SparseVector{Float64,Int64} = copy(C) ;
    x::SparseVector{Float64,Int64} = copy(C)  ;
    x_max::SparseVector{Float64,Int64} = copy(C)  ;
    x_risk::SparseVector{Float64,Int64} = copy(C)  ;
    prio::Vector{Float64} = zeros(nspecies * nsites)  ;
    OmegaW::Vector{Float64} = zeros(nspecies * nsites)  ;
    kappaW::Vector{Float64} = zeros(nspecies * nsites)  ;
    Lambda_perceived::Vector{Float64} = zeros(nspecies * nsites) ;
    D_max::SparseVector{Float64,Int64} = copy(C)  ;
    D_max_basal::SparseVector{Float64,Int64} = copy(C)  ;
    D_max_nonbasal::SparseVector{Float64,Int64} = copy(C)  ;
    Q0::Vector{Float64} = copy(C)  ;
    U0::SparseMatrixCSC{Float64,Int64}  = copy(inv_dist)  ;
    Dd_ratio_basal::SparseMatrixCSC{Float64,Int64}  = copy(inv_dist)  ;
    Dd_ratio_nonbasal::SparseMatrixCSC{Float64,Int64}  = copy(inv_dist)  ;
    KL1_min_D_gamma::SparseMatrixCSC{Float64,Int64} = copy(inv_dist) ;
    KL1_ID::SparseMatrixCSC{Bool, Int64} = spzeros(Bool, nsites * nspecies, nsites * nspecies);
    mul_pool::Vector{Float64} = ones(nspecies * (nsites+1)) ;
    sp_ind::SparseVector{Bool, Int64} = sparse(K .> 0) ;
    any_kappaW::Bool = false ;
end

zero_similar(x, T) = (y = similar(x, T); fill!(y, zero(T)); y)

mutable struct dyn_scratch{T}
    tmp_B::Vector{T}
    tmp_Y::Vector{T}
    tmp_W::Vector{T}
    tmp_G::Vector{T}
    tmp_sp_B::SparseVector{T,Int64}
    e_hat::SparseMatrixCSC{T,Int64}
    r_hat::SparseVector{T,Int64}
    rho_temp::Vector{T}
    drho_temp::Vector{T}
    Q_plus::Vector{T}
    Q_minus::Vector{T}
    Q_resource::Vector{T}
    Q_tilde::Vector{T}
    Lambda_hunger::Vector{T}
    Lambda_fear::Vector{T}
    ell_hunger::Vector{T}
    ell_fear::Vector{T}
    Lambda_observed::Vector{T}
    Q::Vector{T}
    phi_W::Vector{T}
    dB::Vector{T}
    dY::Vector{T}
    tmp_matm1::SparseMatrixCSC{T,Int64}
    tmp_matm2::SparseMatrixCSC{T,Int64}
    tmp_matm3::SparseMatrixCSC{T,Int64}
    tmp_vnm1::Vector{T}
    tmp_vnm2::Vector{T}
    del_tmp_inmig::Vector{T}
    del_tmp_outmig::Vector{T}
    tmp_Dtilde::Vector{T}
    tmp_inv_Dtilde::Diagonal{T,SparseVector{T,Int64}}
    tmp_dsprs1::SparseMatrixCSC{T,Int64}
    tmp_dsprs2::SparseMatrixCSC{T,Int64}
    tmp_Diagonal::Diagonal{T,Vector{T}}
    tmp_F_noB::SparseMatrixCSC{T,Int64}
    tmp_F::SparseMatrixCSC{T,Int64}
    tmp_f_hat::Vector{T}
    tmp_D::SparseMatrixCSC{T,Int64}
    tmp_D_nonbasal::SparseMatrixCSC{T,Int64}
    A_rho1::Vector{T}
    pred_pressure::Vector{T}
end

Base.@kwdef mutable struct params_sparse
    nspecies::Int
    nsites::Int
    L::landscape
    W::foodweb
    D::migration
    Ad::adaptation
    aux::aux_vars
    solver_options::solver_options
    is_extinct = falses(nspecies)
    t_extinct = fill(NaN, nspecies)
    init::Vector{Float64} = zeros(nspecies * nsites * 2) ;
    T_tilde::Vector{Float64} = kron(L.T, ones(nspecies))
    tmp_B::Vector{Float64} = zeros(nspecies * nsites) ;
    tmp_sp_B::SparseVector{Float64,Int64} = spzeros(nspecies * nsites) ;
    tmp_W::Vector{Float64} = zeros(nspecies * nsites) ;
    tmp_Y::Vector{Float64} = zeros(nspecies * nsites) ;
    tmp_G::Vector{Float64} = zeros(nspecies * nsites) ;
    e_hat::SparseMatrixCSC{Float64,Int64} = spzeros(nspecies * nsites, nspecies * nsites) ;
    r_tilde::SparseVector{Float64,Int64} = spzeros(nspecies * nsites) ;
    r_hat::SparseVector{Float64,Int64} = spzeros(nspecies * nsites) ;
    x_hat::SparseVector{Float64,Int64} = spzeros(nspecies * nsites) ;
    rho_temp::Vector{Float64} = zeros(nspecies * nsites) ;
    drho_temp::Vector{Float64} = zeros(nspecies * nsites) ;
    Q_plus_tilde::Vector{Float64} = zeros(nspecies * nsites) ;
    Q_plus::Vector{Float64} = zeros(nspecies * nsites) ;
    Q_minus::Vector{Float64} = zeros(nspecies * nsites) ;
    Q_metab::Vector{Float64} = zeros(nspecies * nsites) ;
    Q_resource::Vector{Float64} = zeros(nspecies * nsites) ;
    Q_tilde::Vector{Float64} = zeros(nspecies * nsites) ;
    Lambda_hunger::Vector{Float64} = zeros(nspecies * nsites) ;
    Lambda_fear::Vector{Float64} = zeros(nspecies * nsites) ;
    ell_hunger::Vector{Float64} = zeros(nspecies * nsites) ;
    ell_fear::Vector{Float64} = zeros(nspecies * nsites) ;
    A_rho1::Vector{Float64} = zeros(nspecies * nsites) ;
    pred_pressure::Vector{Float64} = zeros(nspecies * nsites) ;
    Lambda_observed::Vector{Float64} = zeros(nspecies * nsites) ;
    Q::Vector{Float64} = zeros(nspecies * nsites) ;
    phi_W::Vector{Float64} = zeros(nspecies * nsites) ;
    dB::Vector{Float64} = zeros(nspecies * nsites) ;
    dY::Vector{Float64} = zeros(nspecies * nsites) ;
    tmp_vm1::Vector{Float64} = zeros(nsites) ;
    tmp_matm1::SparseMatrixCSC{Float64,Int64}  = spzeros(nsites * nspecies, nsites * nspecies);
    tmp_matm2::SparseMatrixCSC{Float64,Int64}  = spzeros(nsites * nspecies, nsites * nspecies);
    tmp_matm3::SparseMatrixCSC{Float64,Int64}  = spzeros(nsites * nspecies, nsites * nspecies);
    tmp_Diagmm1::Diagonal{Float64} = Diagonal(zeros(nsites * nspecies, nsites * nspecies)) ;
    tmp_SPindmat::SparseMatrixCSC{Bool, Int64} = spzeros(Bool, nsites * nspecies, nsites * nspecies)
    tmp_vnm1::Vector{Float64} = zeros(nspecies * nsites) ;
    tmp_vnm2::Vector{Float64} = zeros(nspecies * nsites) ;
    del_tmp_inmig::Vector{Float64} = zeros(nspecies * nsites) ;
    del_tmp_outmig::Vector{Float64} = zeros(nspecies * nsites) ;
    tmp_matnm::SparseMatrixCSC{Float64,Int64} = spzeros(nspecies * nsites, nspecies * nsites) ;
    tmp_ind::Vector{Bool} = falses(nspecies * nsites) ;
    tmp_Dtilde::Vector{Float64} = zeros(nspecies * nsites) ;
    tmp_inv_Dtilde::Diagonal{Float64} = Diagonal(spzeros(nspecies * nsites, nspecies * nsites)) ;
    tmp_dsprs1::SparseMatrixCSC{Float64,Int64} = spzeros(nspecies * nsites, nspecies * nsites) ;
    tmp_dsprs2::SparseMatrixCSC{Float64,Int64} = spzeros(nspecies * nsites, nspecies * nsites) ;
    tmp_dsprs3::SparseMatrixCSC{Float64,Int64} = spzeros(nspecies * nsites, nspecies * nsites) ;
    tmp_Diagonal::Diagonal{Float64} = Diagonal(zeros(nspecies * nsites)) ;
    tmp_Diagonal2::Diagonal{Float64} = Diagonal(zeros(nspecies * nsites)) ;
    tmp_Diagonal3::Diagonal{Float64} = Diagonal(zeros(nspecies * nsites)) ;
    tmp_diagind = diagind(tmp_inv_Dtilde);
    tmp_F_noB::SparseMatrixCSC{Float64,Int64} = spzeros(nspecies * nsites, nspecies * nsites) ;
    tmp_F::SparseMatrixCSC{Float64,Int64} = spzeros(nspecies * nsites, nspecies * nsites) ;
    tmp_f_hat::Vector{Float64} = zeros(nspecies * nsites) ;
    tmp_g_hat::SparseMatrixCSC{Float64,Int64}  = spzeros(nsites * nspecies, nsites * nspecies);
    tmp_D::SparseMatrixCSC{Float64,Int64}  = spzeros(nsites * nspecies, nsites * nspecies);
    tmp_D_basal::SparseMatrixCSC{Float64,Int64}  = spzeros(nsites * nspecies, nsites * nspecies);
    tmp_D_nonbasal::SparseMatrixCSC{Float64,Int64}  = spzeros(nsites * nspecies, nsites * nspecies);
    tmp_netmig::Vector{Float64} = zeros(nspecies * nsites) ;
    dyn_cache::GeneralLazyBufferCache = GeneralLazyBufferCache(u -> dyn_scratch(
        zero_similar(tmp_B, eltype(u)), zero_similar(tmp_Y, eltype(u)), zero_similar(tmp_W, eltype(u)), zero_similar(tmp_G, eltype(u)),
        zero_similar(tmp_sp_B, eltype(u)), zero_similar(e_hat, eltype(u)), zero_similar(r_hat, eltype(u)),
        zero_similar(rho_temp, eltype(u)), zero_similar(drho_temp, eltype(u)),
        zero_similar(Q_plus, eltype(u)), zero_similar(Q_minus, eltype(u)), zero_similar(Q_resource, eltype(u)), zero_similar(Q_tilde, eltype(u)),
        zero_similar(Lambda_hunger, eltype(u)), zero_similar(Lambda_fear, eltype(u)),
        zero_similar(ell_hunger, eltype(u)), zero_similar(ell_fear, eltype(u)),
        zero_similar(Lambda_observed, eltype(u)),
        zero_similar(Q, eltype(u)), zero_similar(phi_W, eltype(u)), zero_similar(dB, eltype(u)), zero_similar(dY, eltype(u)),
        zero_similar(tmp_matm1, eltype(u)), zero_similar(tmp_matm2, eltype(u)), zero_similar(tmp_matm3, eltype(u)),
        zero_similar(tmp_vnm1, eltype(u)), zero_similar(tmp_vnm2, eltype(u)),
        zero_similar(del_tmp_inmig, eltype(u)), zero_similar(del_tmp_outmig, eltype(u)),
        zero_similar(tmp_Dtilde, eltype(u)), zero_similar(tmp_inv_Dtilde, eltype(u)),
        zero_similar(tmp_dsprs1, eltype(u)), zero_similar(tmp_dsprs2, eltype(u)), zero_similar(tmp_Diagonal, eltype(u)),
        zero_similar(tmp_F_noB, eltype(u)), zero_similar(tmp_F, eltype(u)), zero_similar(tmp_f_hat, eltype(u)),
        zero_similar(tmp_D, eltype(u)), zero_similar(tmp_D_nonbasal, eltype(u)),
        zero_similar(A_rho1, eltype(u)), zero_similar(pred_pressure, eltype(u))
    ))
end

get_scratch(p::params_sparse, u::AbstractArray{Float64}) = p

function get_scratch(p::params_sparse, u::AbstractArray{T}) where {T}
    get_tmp(p.dyn_cache, u)::dyn_scratch{T}
end

function define_system(L,j,random_vars, new_vars = Dict{Symbol, Any}())
    nsites = L.nsites
    fw_pars = foodweb_pars(
        nspecies = 20,
        nlinks = 100,
        temperature = 0.25,
        connectance = 0.25,
        efficiency_on_plant = 0.545,
        efficiency_on_animal = 0.906,
        m0 = 1e-2,
        Z = 10,
        r0 = exp(-15.68),
        x0 = exp(-16.54),
        a0 = exp(-13.1),
        h0 = exp(9.66),
        K0 = 40,
        br = -0.25,
        bx = -0.31,
        ba = 0.25,
        bh = -0.45,
        bK = 0.28,
        ca = -0.8,
        ch = 0.47,
        c0 = 0.8,
        Er = -0.84,
        Ex = -0.69,
        Ea = -0.38,
        Eh = 0.26,
        EK = 0.71,
        Ec = -0.65,
        T0 = 293,
        x_cost_animals = 2,
        x_cost_basals = 0.5,
        omega = 0.1
    )
    applied_keys = update_struct!(fw_pars, new_vars)
    nspecies = fw_pars.nspecies;
    mig_pars = migration_pars(
        bD = 0.25,
        D0 = 1e-8,
        Q0_scalar = 1e-4,
        U0_scalar = 1e-4,
        gamma0 = 1.0,
        b_gamma = 0.5,
        d0 = floatmax(),
        M0 = floatmin(),
    )
    union!(applied_keys, update_struct!(mig_pars, new_vars))
    ad_pars = adaptation_pars(
        OmegaW = 0.0,
        kappaW = 10.0,
        Wmin = 270.0,
        Wmax = 315.0,
        epsilon = 0.1
    )
    union!(applied_keys, update_struct!(ad_pars, new_vars))
    solver_opt = solver_options(
        counter = 1,
        mod = 1e5,
        absTol = 1e-9,
        relTol = 1e-6,
        threshold = 1e-4
    )
    union!(applied_keys, update_struct!(solver_opt, new_vars))
    fw_pars.seed_number = j
    fw_pars.rng_seed = MersenneTwister(j)
    verify_applied_params!(new_vars, applied_keys, (fw_pars, mig_pars, ad_pars, solver_opt))
    verify_param_has_effect!(fw_pars, new_vars, nspecies)
    W = foodweb(
        foodweb_pars = fw_pars,
        nspecies = nspecies
    )
    if typeof(random_vars) == Dict{Symbol, Array{Float64}}
        W.adjacency = random_vars[:adjacency]
        W.trophic_level = random_vars[:trophic_level]
        W.M = random_vars[:M]
    elseif nspecies == 2
        W.adjacency = [0 1; 0 0]
        W.trophic_level = [0.0, 1.0]
        W.M = fw_pars.m0 * (fw_pars.Z .^ (W.trophic_level + fw_pars.omega * 2.0 * (rand(fw_pars.rng_seed, Uniform(0, 1.0), length(W.trophic_level)) .- 0.5)))
    elseif nspecies == 3
        W.adjacency = [0 1 0; 0 0 1; 0 0 0]
        W.trophic_level = [0.0, 1.0, 2.0]
        W.M = fw_pars.m0 * (fw_pars.Z .^ (W.trophic_level + fw_pars.omega * 2.0 * (rand(fw_pars.rng_seed, Uniform(0, 1.0), length(W.trophic_level)) .- 0.5)))
    else
        adj_converged = false
        while !adj_converged
            try
                adjacency = gen_niche_model(fw_pars.connectance, nspecies, 1, fw_pars.seed_number)
                adjacency = adjacency .- Diagonal(diag(adjacency))
                tmp1 = vec(sum(adjacency, dims=1) .== 0)
                tmp2 = vec(sum(adjacency, dims=1) .!= 0)
                adjacency = hcat(adjacency[:, tmp1], adjacency[:, tmp2])
                adjacency = vcat(adjacency[tmp1, :], adjacency[tmp2, :])
                W.adjacency = adjacency
                W.trophic_level = TroPos_prey_av(W.adjacency)
                if maximum(W.trophic_level) < 10
                    adj_converged = true
                end
            catch e
            end
        end
        W.M = fw_pars.m0 * (fw_pars.Z .^ (W.trophic_level + fw_pars.omega * 2.0 * (rand(fw_pars.rng_seed, Uniform(0, 1.0), length(W.trophic_level)) .- 0.5)))
      end
    W.nbasals = sum(W.trophic_level .== 0.0)
    W.alpha = Matrix{Float64}(I, W.nspecies, W.nspecies)
    for i in 1:W.nspecies, j in 1:W.nspecies
        if i != j
            W.alpha[i, j] = 0.2
        end
    end
    W.e = [fw_pars.efficiency_on_plant * ones(W.nbasals, 1); fw_pars.efficiency_on_animal * ones(W.nspecies - W.nbasals, 1)]
    try
        W.coherence = q_gppm_coherence(W.adjacency)
    catch
        W.coherence = 0.2
    end
    coefs_foodweb!(W)
    D = migration(
    migration_pars = mig_pars,
    foodweb_pars = fw_pars,
    L = L
    )
    coefs_migration!(D, mig_pars, W)
    Ad = adaptation(
    adaptation_pars = ad_pars,
    foodweb_pars = fw_pars
    )
    coefs_adaptation!(Ad, ad_pars, W)
    aux = makeaux(L, W, D, Ad);
    if L.species_pool
        B_init = 0.0 * repeat(ones(fw_pars.nspecies) / (L.nsites + L.species_pool - 1), L.nsites + L.species_pool)
        B_init[end-fw_pars.nspecies+1:end] .= 1e-7 * ones(fw_pars.nspecies) / (mig_pars.D0 + 1e-50)
    else
        B_init = repeat(0.1 .*ones(nspecies)/nsites, nsites) ;
    end
    W_init = repeat(293*ones(nspecies), nsites + L.species_pool) ;
    init = [B_init; B_init.*W_init] ;
    p = params_sparse(L = L, nspecies = nspecies, nsites = nsites+ L.species_pool,
    W = W, D = D, Ad = Ad, aux = aux, init = init, solver_options = solver_opt)
    p.tmp_D_basal .= p.aux.Dd_ratio_basal;
    threshold!(p.tmp_D_basal, p.D.migration_pars.mig_threshold)
    p.tmp_D .= p.tmp_D_basal
    return p
end

function resize_system(p, old_init)
    nsites = p.L.nsites;
    nspecies = p.W.foodweb_pars.nspecies-sum(p.is_extinct);
    id_no_extinct = .!p.is_extinct;
    W_new = foodweb(
        foodweb_pars = p.W.foodweb_pars,
        nspecies = nspecies
    )
    W_new.foodweb_pars = p.W.foodweb_pars
    W_new.nspecies = nspecies
    W_new.nbasals = sum(W_new.trophic_level .== 0.0)
    W_new.adjacency = p.W.adjacency[id_no_extinct, id_no_extinct]
    W_new.trophic_level = p.W.trophic_level[id_no_extinct]
    W_new.coherence = q_gppm_coherence(W_new.adjacency)
    W_new.M = p.W.M[id_no_extinct]
    W_new.A = p.W.A[id_no_extinct, id_no_extinct]
    W_new.H = p.W.H[id_no_extinct, id_no_extinct]
    W_new.C = p.W.C[id_no_extinct]
    W_new.r = p.W.r[id_no_extinct]
    W_new.alpha = p.W.alpha[id_no_extinct, id_no_extinct]
    W_new.K = p.W.K[id_no_extinct]
    W_new.x = p.W.x[id_no_extinct]
    W_new.e = p.W.e[id_no_extinct, id_no_extinct]
    D_new = migration(
        migration_pars = p.D.migration_pars,
        foodweb_pars = p.D.foodweb_pars,
        L = p.D.L
    )
    coefs_migration!(D_new, p.D.migration_pars, W_new)
    Ad_new = adaptation(
        adaptation_pars = p.Ad.adaptation_pars,
        foodweb_pars = p.Ad.foodweb_pars
    )
    Ad_new.prio = p.Ad.prio[id_no_extinct]
    Ad_new.OmegaW = p.Ad.OmegaW[id_no_extinct]
    Ad_new.kappaW = p.Ad.kappaW[id_no_extinct]
    aux_new = makeaux(p.L, W_new, D_new, Ad_new);
    id_init = repeat(repeat(id_no_extinct, nsites + p.L.species_pool),2);
    init = old_init[id_init];
    p_new = params_sparse(L = p.L, nspecies = nspecies, nsites = nsites+ p.L.species_pool,
    W = W_new, D = D_new, Ad = Ad_new, aux = aux_new, init = init, solver_options = p.solver_options)
    p_new.tmp_D_basal .= p_new.aux.Dd_ratio_basal;
    threshold!(p_new.tmp_D_basal, p_new.D.migration_pars.mig_threshold)
    p_new.tmp_D .= p_new.tmp_D_basal
    return p_new
end

function makeaux(L, W, D, Ad)
    nspecies = W.nspecies
    nsites_tot = L.nsites + L.species_pool
    aux = aux_vars(nspecies = W.nspecies, nsites = nsites_tot)
    aux.inv_dist= sparse(kron(L.inv_dist, Matrix(I, nspecies, nspecies)))
    aux.KL1= sparse(kron(L.dist .> 0, Matrix(I, nspecies, nspecies)))
    tmpm = Matrix(1.0I, nsites_tot, nsites_tot)
    if L.species_pool
        tmpm[end, end] = 0.0
    end
    tmpv = ones(nsites_tot)
    if L.species_pool
        tmpv[end] = 0.0
    end
    aux.Tr= sparse(kron(tmpm, W.adjacency))
    aux.A = sparse(kron(tmpm, W.A))
    aux.H = sparse(kron(tmpm, W.H))
    aux.C = sparse(kron(tmpv, W.C))
    aux.alpha= sparse(kron(tmpm, W.alpha))
    aux.e = sparse(kron(tmpm, W.e))
    aux.r= sparse(kron(tmpv, W.r))
    aux.K= sparse(kron(tmpv, W.K)) .* kron(L.K_factor, sparse(ones(nspecies)))
    aux.x= sparse(kron(tmpv, W.x))
    tmp = ones(nspecies)
    aux.r= sparse(aux.r.* kron(arrhenius(L.T, W.foodweb_pars.Er, W.foodweb_pars.T0), tmp))
    basal_idx = repeat(W.trophic_level.== 0, nsites_tot)
    aux.x= sparse(aux.x.* kron(arrhenius(L.T, W.foodweb_pars.Ex, W.foodweb_pars.T0), tmp))
    aux.x_risk= aux.x* W.foodweb_pars.x_cost_animals
    aux.x_risk[basal_idx] .= aux.x[basal_idx]* W.foodweb_pars.x_cost_basals
    aux.x_risk= sparse(aux.x_risk)
    aux.A= sparse(aux.A* diagm(kron(arrhenius(L.T, W.foodweb_pars.Ea, W.foodweb_pars.T0), tmp)))
    aux.H= sparse(aux.H* diagm(kron(arrhenius(L.T, W.foodweb_pars.Eh, W.foodweb_pars.T0), tmp)))
    aux.AH= sparse(aux.A.* aux.H)
    aux.A2H = sparse(aux.A.* aux.AH)
    aux.AHtransp= sparse(copy(aux.AH'))
    if K_TEMPERATURE[]
        aux.K= sparse(aux.K.* kron(arrhenius(L.T, W.foodweb_pars.EK, W.foodweb_pars.T0), tmp))
    else
        aux.K= sparse(aux.K.* kron(arrhenius(L.T[1].*ones(size(L.T)), W.foodweb_pars.EK, W.foodweb_pars.T0), tmp))
    end
    aux.C= sparse(aux.C.* kron(arrhenius(L.T, W.foodweb_pars.Ec, W.foodweb_pars.T0), tmp))
    aux.prio= sparse(kron(tmpv, Ad.prio))
    aux.OmegaW= sparse(kron(tmpv, Ad.OmegaW))
    aux.kappaW= sparse(kron(tmpv, Ad.kappaW))
    aux.D_max_basal= sparse(repeat(D.Di_max_basal, nsites_tot))
    aux.D_max_nonbasal= sparse(repeat(D.Di_max_nonbasal, nsites_tot))
    aux.Lambda_perceived = sparse(kron(tmpv, D.Lambda_perceived_max))
    aux.Q0   = sparse(kron(tmpv, D.Q0i))
    aux.U0   = sparse(kron(L.dist .> 0, diagm(D.U0i)))
    aux.Dd_ratio_basal = sparse(diagm(sparse(aux.D_max_basal)) * aux.inv_dist)
    aux.Dd_ratio_nonbasal = sparse(diagm(sparse(aux.D_max_nonbasal)) * aux.inv_dist)
    aux.KL1_min_D_gamma= aux.KL1.- D.gamma
    aux.KL1_ID= aux.KL1.> 0
    aux.sp_ind .= vec(sparse(aux.K .> 0))
    aux.any_kappaW = any(aux.kappaW .> 0)
    if L.species_pool
        aux.mul_pool = ones(nspecies * nsites_tot);
        aux.mul_pool[end-nspecies+1:end] .= 0.0;
    end
    return aux
end

function update_struct!(old_vars, new_vars)
    applied = Set{Symbol}()
    if !isempty(new_vars)
        type = typeof(old_vars)
        new_vars = Dict(new_vars)
        for (key, value) in new_vars
            key_sym = Symbol(key)
            if hasfield(type, key_sym)
                try
                    setfield!(old_vars, key_sym, convert(fieldtype(type, key_sym), value))
                    push!(applied, key_sym)
                catch e
                    error("update_struct!: could not set $(key) to $(repr(value)) on $(type) " *
                          "(field type $(fieldtype(type, key_sym))). Original error: $(e)")
                end
            end
        end
    end
    return applied
end

function verify_applied_params!(new_vars, applied_keys, structs)
    isempty(new_vars) && return nothing
    never_applied = Symbol[]
    overwritten = String[]
    for (key, value) in Dict(new_vars)
        key_sym = Symbol(key)
        if !(key_sym in applied_keys)
            push!(never_applied, key_sym)
            continue
        end
        for s in structs
            hasfield(typeof(s), key_sym) || continue
            actual = getfield(s, key_sym)
            same = (actual isa Number && value isa Number) ? isapprox(actual, value) : actual == value
            same || push!(overwritten,
                "$(key_sym) on $(typeof(s)): requested $(repr(value)), holds $(repr(actual))")
        end
    end
    if !isempty(never_applied) || !isempty(overwritten)
        msg = "define_system: requested parameters were NOT applied -- refusing to run on default " *
              "values.\n"
        if !isempty(never_applied)
            known = sort!(unique!([string(f) for s in structs for f in fieldnames(typeof(s))]))
            msg *= "  not a field of any parameter struct: $(join(never_applied, ", "))\n" *
                   "    check the spelling against the known fields below.\n" *
                   "    known fields: $(join(known, ", "))\n"
        end
        if !isempty(overwritten)
            msg *= "  set but then overwritten:\n    " * join(overwritten, "\n    ") * "\n"
        end
        error(msg)
    end
    return nothing
end

function verify_param_has_effect!(fw_pars, new_vars, nspecies)
    (isempty(new_vars) || nspecies <= 3) && return nothing
    requested = Dict(new_vars)
    haskey(requested, :connectance) || return nothing
    default_c = getfield(foodweb_pars(), :connectance)
    c = fw_pars.connectance
    isapprox(c, default_c) && return nothing
    seed = fw_pars.seed_number
    if gen_niche_model(c, nspecies, 1, seed) == gen_niche_model(default_c, nspecies, 1, seed)
        error("define_system: connectance=$(c) produces the same food web as the default " *
              "$(default_c) at seed $(seed) -- the parameter is set but has no effect on the " *
              "generated network, so this sweep would be a no-op (compare foodweb_pars.temperature, " *
              "which is inert for nspecies>3). Check that gen_niche_model still consumes it.")
    end
    return nothing
end
