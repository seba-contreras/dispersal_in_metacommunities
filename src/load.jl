# =============================================================================================
# Loader for the metacommunity model.
#
#   include("src/load.jl")
#
# This is the only new file in src/. It does what the header of the production entry point
# (main_cluster_HvsF_reduced.jl) did: load the packages, declare the three container structs the
# model files expect to find already defined, and include the three model files.
#
# The three model files carry the production code with the definitions no entry point reaches
# removed, the progress printing removed and the comments rewritten; the executable code is
# otherwise identical to production.
#
# Packages dropped from the production header because nothing in the three model files uses them:
# MAT, Plots, BenchmarkTools, StaticArrays, JLD2, SparseDiffTools, and -- after the pruning --
# SparseConnectivityTracer and ArrayInterface, which only build_jac_sparsity used.
# =============================================================================================

using Distributions
using LinearAlgebra
using Random
using SparseArrays
using Statistics
using OrdinaryDiffEq
using PreallocationTools: GeneralLazyBufferCache, get_tmp

# Intel-only. MKL and MKLSparse are the BLAS and sparse backends the production runs used, and are
# loaded by default so that the deposited environment is the production one. Nothing in the code
# names either package: on a machine without them, delete these two lines. Results do not depend
# on the linear-algebra backend (Supplementary Information, Section S1.6).
using MKLSparse
using MKL

# ---------------------------------------------------------------------------------------------
# Container structs, copied unchanged from the production entry point. The three model files
# refer to `landscape` by name, so it has to exist before they are included.
# ---------------------------------------------------------------------------------------------

Base.@kwdef mutable struct landscape
    nsites::Int64 = 50 ;
    species_pool::Bool = true;
    dist::Matrix{Float64} = zeros(nsites,nsites+species_pool) ;
    inv_dist::Matrix{Float64} = ones(nsites,nsites+species_pool) ;
    xP::Vector{Float64} = zeros(nsites+species_pool) ;
    yP::Vector{Float64} = zeros(nsites+species_pool) ;
    T::Vector{Float64} = 293*ones(nsites+species_pool) ;
    K_factor::Vector{Float64} = ones(nsites+species_pool) ;
end

Base.@kwdef mutable struct aux_pars
    nspecies::Int64 = 20;
    nsites::Int64 = 50;
    counter::Float64 = 1 ;
    mod::Float64 = 1e6;
    absTol::Float64 = 1e-8;
    relTol::Float64 = 1e-10;
    threshold::Float64 = 1e-6; #extinction threshold, total biomass
end

Base.@kwdef mutable struct results
    w::Int64 = 100;
    nspecies::Int64 = 20;
    nsites::Int64 = 100;
    alpha_wk::Vector{Float64} = zeros(nsites)
    alpha_wM::Float64 = 0.0
    alpha_uk::Vector{Float64} = zeros(nsites)
    alpha_uM::Float64 = 0.0
    beta_wM::Float64 = 0.0
    beta_uM::Float64 = 0.0
    beta_Jwk::Vector{Float64} = zeros(nsites)
    beta_JwM::Float64 = 0.0
    beta_Juk::Vector{Float64} = zeros(nsites)
    beta_JuM::Float64 = 0.0
    gamma_wM::Float64 = 0.0
    gamma_uM::Float64 = 0.0
    M::Matrix{Float64} = zeros(w,nspecies*nsites);
end

const _MODEL_DIR = @__DIR__

include(joinpath(_MODEL_DIR, "general_functions_newpaper_reduced.jl"))
include(joinpath(_MODEL_DIR, "define_system_newpaper_reduced.jl"))
include(joinpath(_MODEL_DIR, "functions_optimized_HvsF_reduced.jl"))
