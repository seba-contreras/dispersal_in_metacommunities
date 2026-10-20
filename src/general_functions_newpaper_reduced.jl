# Food web, landscape and dispersal coefficients (production code, comments and logging removed)
function gen_niche_model(connectance, species_qty, contiguity,rand_seed)
    @assert 0 <= connectance <= 0.49
    @assert 0 <= contiguity <= 1
    @assert species_qty >= 1
    rng = MersenneTwister(rand_seed)
    niche_value = sort(rand(rng,species_qty))
    beta_par = (1/(2*connectance))-1;
    X = rand(rng,Beta(1,beta_par), species_qty);
    range_NM = niche_value .* X
    range_GNM = contiguity * range_NM;
    range_GNM[1] = 0
    center = rand(rng, species_qty) .* (niche_value .- range_GNM/2) .+ range_GNM/2;
    left_boundary  = center .- range_GNM/2;
    right_boundary = center .+ range_GNM/2;
    A = zeros(species_qty,species_qty);
    for j = 1:species_qty
        prey_in_range = (left_boundary[j] .< niche_value) .& (niche_value .< right_boundary[j])
        prey_is_lower_niche = (niche_value .< niche_value[j])
        A[:, j] .= prey_in_range .& prey_is_lower_niche
    end
    deltak = round.((1 .- contiguity) .* range_NM .* species_qty)
    predators = findall(x->x>0, deltak)
    for j in predators
        candidate_preys = findall(x->x<niche_value[j], niche_value)
        current_prey_indices = findall(A[:, j] .== 1)
        candidate_preys = setdiff(candidate_preys, current_prey_indices)
        n = length(candidate_preys)
        candidate_preys = candidate_preys[randperm(rng, n)]
        A[candidate_preys[1:min(deltak[j],n)],j] .= 1
    end
    col_sums = vec(sum(A, dims=1))
    row_sums = vec(sum(A, dims=2))
    basal_species_indices = findall(col_sums .== 0)
    isolated_species_indices = findall(row_sums .== 0)
    isolated_basal = intersect(basal_species_indices, isolated_species_indices)
    if !isempty(isolated_basal)
        for i in isolated_basal
            candidate_predators = findall(niche_value .> niche_value[i])
            if !isempty(candidate_predators)
                j = rand(rng, candidate_predators)
                A[i, j] = 1
            else
            end
        end
    end
    base_species = findall(x -> sum(A[:,x]) == 0, 1:species_qty)
    non_base_species = setdiff(1:species_qty, base_species)
    order = vcat(base_species, non_base_species)
    A = A[order, order]
    return A
end

function q_gppm_coherence(A)
    TP  = TroPos_prey_av(A)
    D = (transpose(TP) .- TP)
    q1 = std(D[A.!==0.0])
    tmp = D .* A
    q2 = sqrt(max(mean(tmp[tmp .!= 0.0].^2) - 1,0))
    return q1
end

function TroPos_prey_av(Na)
    V = diag(Na)
    M = diagm(V)
    Mat = Na - M
    TP = zeros(size(Mat, 1))
    ss = transpose(sum(Mat, dims=1))
    s = vec(ss .!= 0)
    T1 = Mat[:, s]
    D = diagm(1 ./ ss[s])
    T2 = T1 * D
    Q = T2[s, :]'
    L = ones(maximum(size(Q)))
    y = (I - Q) \ L
    TP[s] = y
    return TP
end

function coefs_foodweb!(W)
    Coef_A = W.foodweb_pars.a0 * (W.M .^ W.foodweb_pars.ba * W.M' .^ W.foodweb_pars.ca) .* W.adjacency
    Coef_H = W.foodweb_pars.h0 * (W.M .^ W.foodweb_pars.bh * W.M' .^ W.foodweb_pars.ch) .* W.adjacency
    Coef_C = W.foodweb_pars.c0 * ones(W.foodweb_pars.nspecies)
    Coef_C[1:W.nbasals] .= 0
    Coef_r = W.foodweb_pars.r0 * W.M .^ W.foodweb_pars.br
    Coef_r[W.nbasals+1:end] .= 0
    Coef_alpha = W.alpha
    K_capacity = W.foodweb_pars.K0 * W.M .^ W.foodweb_pars.bK
    K_capacity[W.nbasals+1:end] .= 0
    Coef_x = W.foodweb_pars.x0 * W.M .^ W.foodweb_pars.bx
    Coef_x[1:W.nbasals] .= 0.0
    Coef_e = [W.foodweb_pars.efficiency_on_plant * ones(W.nbasals, W.foodweb_pars.nspecies);
              W.foodweb_pars.efficiency_on_animal * ones(W.foodweb_pars.nspecies - W.nbasals, W.foodweb_pars.nspecies)] .* W.adjacency
    W.A = Coef_A
    W.H = Coef_H
    W.C = Coef_C
    W.r = Coef_r
    W.alpha = Coef_alpha
    W.K = K_capacity
    W.x = Coef_x
    W.e = Coef_e
    return nothing
end

function coefs_adaptation!(Ad, adaptation_pars, foodweb)
    ones_nspecies = ones(foodweb.nspecies)
    Ad.prio   = adaptation_pars.p * ones_nspecies
    Ad.OmegaW = adaptation_pars.OmegaW * ones_nspecies
    Ad.kappaW = adaptation_pars.kappaW * ones_nspecies
    return nothing
end

function coefs_migration!(D, migration_pars, W)
    L = D.L
    ones_nspecies = ones(size(W.M))
    D.Di_max= migration_pars.D0.* W.M.^ migration_pars.bD
    D.Di_max_basal = D.Di_max .* (W.trophic_level .== 0)
    D.Di_max_nonbasal = D.Di_max .* (W.trophic_level .> 0)
    D.Q0i= migration_pars.Q0_scalar* ones_nspecies
    D.U0i = (MIGRATION_LAMBDA_MODE[] === :normalised ? migration_pars.u0_diff : migration_pars.U0_scalar) * ones_nspecies
    if MIGRATION_LAMBDA_MODE[] === :normalised
        D.Lambda_perceived_max = migration_pars.ell_0 .* ones_nspecies .* (W.trophic_level .> 0)
    else
        D.Lambda_perceived_max = migration_pars.L0 * W.M.^ migration_pars.bL .* (W.trophic_level .> 0)
    end
    norm_Dist = (L.dist .> 0) .* (1 ./ sum(L.dist .> 0, dims=2))
    TL = W.trophic_level .> 0
    D.dist_for_migration = kron(norm_Dist, diagm(TL))
    T1 = kron(L.dist, Matrix(1.0I, W.nspecies, W.nspecies))
    T2 = kron(L.dist .> 0, diagm(migration_pars.d0* ones_nspecies))
    T3 = zeros((L.nsites + L.species_pool) * W.nspecies, (L.nsites + L.species_pool) * W.nspecies)
    nz = findall(x -> x != 0, T2)
    T3[nz].= 1.0 ./ (T1[nz].+ T2[nz])
    T4 = T2 .* T3
    T5 = diagm(W.M.^ migration_pars.b_gamma./ (W.M.^ migration_pars.b_gamma.+ migration_pars.M0.^ migration_pars.b_gamma))
    T6 = kron(L.dist .> 0, T5)
    D.gamma= migration_pars.gamma0* (T4 .* T6)
    if migration_pars.gamma0 == 1
        D.gamma[D.gamma .> 0] .= 1.0
    end
    return nothing
end

const T_WARMUP = Ref(1e8)

const WARMUP_ISOLATED = Ref(false)

const ANCHOR_REF = Ref(false)

const LAST_STATE = Ref{Any}(nothing)

function anchor_lambda_ref!(p)
    MIGRATION_LAMBDA_MODE[] === :normalised || error("anchor_lambda_ref! requires MIGRATION_LAMBDA_MODE[] === :normalised")
    p.D.migration_pars.D0 != 0.0 || error("anchor_lambda_ref! needs D0 != 0 so that Lambda_observed is computed")
    u0 = copy(p.init); du = similar(u0)
    update_derivatives!(u0, du, p, 0.0)
    nsp = p.nspecies
    tl = p.W.trophic_level .> 0
    lam_home = copy(p.Lambda_observed[1:nsp]) .* tl
    p.D.Lambda_perceived_max = (lam_home .+ p.D.migration_pars.ell_0) .* tl
    nrep = length(p.aux.Lambda_perceived) ÷ nsp
    p.aux.Lambda_perceived = sparse(kron(ones(nrep), p.D.Lambda_perceived_max))
    return nothing
end

function bridges_generator(mode, nbridges)
    if mode == "parallel"
        xP = [0; ones(nbridges); 2]
        yP = [0; range(-(nbridges-1)/2, (nbridges-1)/2, nbridges); 0]
        yP .+= minimum(yP)
        dist = zeros(nbridges+2, nbridges+2)
        for a = 1:nbridges+2
            for b = 1:nbridges+2
                if (a == 1 && 2 <= b <= nbridges+1) || (b == 1 && 2 <= a <= nbridges+1)
                    dist[a, b] = sqrt((xP[a] - xP[b])^2 + (yP[a] - yP[b])^2)
                elseif (a == nbridges+2 && 2 <= b <= nbridges+1) || (b == nbridges+2 && 2 <= a <= nbridges+1)
                    dist[a, b] = sqrt((xP[a] - xP[b])^2 + (yP[a] - yP[b])^2)
                end
            end
        end
    elseif mode == "serial"
        xP = [0; 1:nbridges; nbridges+1]
        yP = zeros(nbridges+2)
        dist = zeros(nbridges+2, nbridges+2)
        for a = 1:nbridges+1
            dist[a, a+1] = 1
            dist[a+1, a] = 1
        end
    else
        error("Invalid mode. Use 'parallel' or 'serial'.")
    end
    return dist, xP, yP
end

function arrhenius(T::Vector, AE::Number, T0::Number)
    kT = 8.617E-5
    r = exp.(AE .* (T0 .- T) ./ (kT .* T .* T0))
    return r
 end
 function arrhenius(T, AE::Number, T0::Number)
    kT = 8.617E-5
    r = exp.(AE .* (T0 .- T) ./ (kT .* T .* T0))
    return r
 end
 function gendistance(M)
    M_new = copy(M)
    for ind in findall(M .== 0.0)
        M_new[ind] = Inf
    end
    return M_new
end
