# Copyright (c) 2025 Quan-feng WU <wuquanfeng@ihep.ac.cn>
# 
# This software is released under the MIT License.
# https://opensource.org/licenses/MIT

# Preliminaries

using Distributed

# addprocs(24, exeflags="--project=$(@__DIR__)")
@info """
Added $(nworkers()) workers for $(basename(@__FILE__)).
Please run the following command to start the workers if the number of workers is not your desired one:
`julia --project --procs=<number of workers> $(basename(@__FILE__))`
"""

@everywhere using DelimitedFiles,
    Statistics

@everywhere using ArbNumerics,
    DataInterpolations, 
    DifferentialEquations,
    Format,
    ForwardDiff,
    JLD2,
    SpecialFunctions

@everywhere using NaturalUnits

@everywhere include("tool_script-ArbNumerics_compat.jl")
@everywhere include("tool_script-directories.jl")
@everywhere include("tool_script-geomspace.jl")
@everywhere include("tool_script-parameters.jl")

@everywhere include("tool_script-N_relativistic_species.jl")

@everywhere include("tool_script-hadrons_from_PBH.jl")

@everywhere function evolution_system!(du, u, p, η)
    a = exp(η)
    log_t_in_EU, log_ρ_SM_in_EU, log_m_PBH_in_EU, log_Xₙ,
        log_n_π⁻_in_EU, log_n_π⁺_in_EU,
        log_n_K⁻_in_EU, log_n_K⁰ᴸ_in_EU,
        log_n_p⁻_in_EU, log_n_n̄_in_EU = u
    a_ini, n_PBH_ini, log_m_PBH_evaporated_in_EU = p

    PBH_evaporated_flag = log_m_PBH_in_EU ≤ log_m_PBH_evaporated_in_EU

    t = EU(exp(log_t_in_EU), -1)
    ρ_SM = EU(exp(log_ρ_SM_in_EU), 4)
    m_PBH = EU(exp(log_m_PBH_in_EU), 1)
    Xₙ = exp(log_Xₙ)
    n_π⁻ = EU(exp(log_n_π⁻_in_EU < -100 ? -100 : log_n_π⁻_in_EU), 3)
    n_π⁺ = EU(exp(log_n_π⁺_in_EU < -100 ? -100 : log_n_π⁺_in_EU), 3)
    n_K⁻ = EU(exp(log_n_K⁻_in_EU < -100 ? -100 : log_n_K⁻_in_EU), 3)
    n_K⁰ᴸ = EU(exp(log_n_K⁰ᴸ_in_EU < -100 ? -100 : log_n_K⁰ᴸ_in_EU), 3)
    n_p⁻ = EU(exp(log_n_p⁻_in_EU < -100 ? -100 : log_n_p⁻_in_EU), 3)
    n_n̄ = EU(exp(log_n_n̄_in_EU < -100 ? -100 : log_n_n̄_in_EU), 3)

    n_PBH = PBH_evaporated_flag ? zero(n_PBH_ini) : n_PBH_ini * (a_ini / a)^3
    T_PBH = T_BH(m_PBH)
    T_SM = from_ρ_to_T(ρ_SM)

    n_γ = 2 * ζ₃ * T_SM^3 / π^2
    n_B = η_B * n_γ

    x = Q / T_SM
    ρ_PBH = m_PBH * n_PBH

    N_PBH = N_BH(T_PBH)
    Γₙ_SM = (255 / τ_n) * (12 + 6 * x + x^2) / x^5
    ρ_total = ρ_SM + ρ_PBH

    H = sqrt(ρ_total / (3 * NU.M_Pl^2))
    d_log_t_dη = inv(H * t)

    d_ln_N_ρ_d_ln_T = EUval(GeV, T_SM) * ForwardDiff.derivative(T_in_GeV -> (log ∘ Nᵨ)(GeV, T_in_GeV), EUval(GeV, T_SM))
    d_ln_N_s_d_ln_T = EUval(GeV, T_SM) * ForwardDiff.derivative(T_in_GeV -> (log ∘ Nₛ)(GeV, T_in_GeV), EUval(GeV, T_SM))

    d_m_PBH_dt = -N_PBH * NU.m_Pl^4 / m_PBH^2
    PBH_evaporated_flag && (d_m_PBH_dt = zero(d_m_PBH_dt))

    d_log_m_PBH_dη = d_m_PBH_dt / (H * m_PBH)
    # d_log_ρ_SM_dη = -4 - d_m_PBH_dt * n_PBH / (H * ρ_SM)
    d_log_ρ_SM_dη = -4 + d_ln_N_ρ_d_ln_T / (3 + d_ln_N_s_d_ln_T) - d_m_PBH_dt * n_PBH / (H * ρ_SM)

    ### Xₙ evolution ##################################
    dXₙ_dt_SM = -Γₙ_SM * (Xₙ - (1 - Xₙ) * exp(-x))
    dXₙ_dt_decay = -Xₙ / τ_n
    dXₙ_dt_π = (1 - Xₙ) * n_π⁻ * σv_π⁻_pTOn(T_SM) - Xₙ * n_π⁺ * σv_π⁺_nTOp(T_SM)
    dXₙ_dt_K⁻ = (1 - Xₙ) * n_K⁻ * σv_K⁻_pTOn(T_SM) - Xₙ * n_K⁻ * σv_K⁻_nTOp(T_SM)
    dXₙ_dt_K⁰ᴸ = (1 - Xₙ) * n_K⁰ᴸ * σv_K⁰ᴸ_pTOn(T_SM) - Xₙ * n_K⁰ᴸ * σv_K⁰ᴸ_nTOp(T_SM)
    dXₙ_dt_p⁻ = -Xₙ * n_p⁻ * σv_pp⁻_nTOp(T_SM)
    dXₙ_dt_n̄ = (1 - Xₙ) * n_n̄ * σv_nn̄_pTOn(T_SM)

    dXₙ_dt = dXₙ_dt_SM + dXₙ_dt_decay +
                dXₙ_dt_π + dXₙ_dt_K⁻ + dXₙ_dt_K⁰ᴸ +
                dXₙ_dt_p⁻ + dXₙ_dt_n̄
    dXₙ_dη = dXₙ_dt / (H * Xₙ)
    ##################################################

    ### number density of hadronss evolution ###########
    d_n_π_dt_from_PBH = dN_over_dt_π(m_PBH) * n_PBH
    d_n_K_dt_from_PBH = dN_over_dt_K(m_PBH) * n_PBH
    d_n_K⁰ᴸ_dt_from_PBH = dN_over_dt_K⁰ᴸ(m_PBH) * n_PBH
    d_n_proton_dt_from_PBH = dN_over_dt_proton(m_PBH) * n_PBH
    d_n_neutron_dt_from_PBH = dN_over_dt_neutron(m_PBH) * n_PBH

    d_n_π⁻_dt = d_n_π_dt_from_PBH - Γ_π⁻ * n_π⁻ -
                    σv_π⁻_pTOn(T_SM) * (1 - Xₙ) * n_B * n_π⁻
    d_n_π⁺_dt = d_n_π_dt_from_PBH - Γ_π⁺ * n_π⁺ -
                    σv_π⁺_nTOp(T_SM) * Xₙ * n_B * n_π⁺
    d_n_K⁻_dt = d_n_K_dt_from_PBH - Γ_K⁻ * n_K⁻ -
                    σv_K⁻_nTOn(T_SM) * Xₙ * n_B * n_K⁻ -
                    σv_K⁻_nTOp(T_SM) * Xₙ * n_B * n_K⁻ -
                    σv_K⁻_pTOn(T_SM) * (1 - Xₙ) * n_B * n_K⁻ -
                    σv_K⁻_pTOp(T_SM) * (1 - Xₙ) * n_B * n_K⁻
    d_n_K⁰ᴸ_dt = d_n_K⁰ᴸ_dt_from_PBH - Γ_K⁰ᴸ * n_K⁰ᴸ -
                    σv_K⁰ᴸ_nTOn(T_SM) * Xₙ * n_B * n_K⁰ᴸ -
                    σv_K⁰ᴸ_nTOp(T_SM) * Xₙ * n_B * n_K⁰ᴸ -
                    σv_K⁰ᴸ_pTOn(T_SM) * (1 - Xₙ) * n_B * n_K⁰ᴸ -
                    σv_K⁰ᴸ_pTOp(T_SM) * (1 - Xₙ) * n_B * n_K⁰ᴸ
    d_n_p⁻_dt = d_n_proton_dt_from_PBH -
                    σv_pp⁻_nTOp(T_SM) * Xₙ * n_B * n_p⁻ -
                    σv_pp⁻_pTOp(T_SM) * (1 - Xₙ) * n_B * n_p⁻
    d_n_n̄_dt = d_n_neutron_dt_from_PBH -
                    σv_nn̄_nTOn(T_SM) * Xₙ * n_B * n_n̄ -
                    σv_nn̄_pTOn(T_SM) * (1 - Xₙ) * n_B * n_n̄
    ##################################################

    du[1] = d_log_t_dη
    du[2] = d_log_ρ_SM_dη
    du[3] = d_log_m_PBH_dη
    du[4] = dXₙ_dη
    du[5] = iszero(n_π⁻) ? 0 : d_n_π⁻_dt / (H * n_π⁻)
    du[6] = iszero(n_π⁺) ? 0 : d_n_π⁺_dt / (H * n_π⁺)
    du[7] = iszero(n_K⁻) ? 0 : d_n_K⁻_dt / (H * n_K⁻)
    du[8] = iszero(n_K⁰ᴸ) ? 0 : d_n_K⁰ᴸ_dt / (H * n_K⁰ᴸ)
    du[9] = iszero(n_p⁻) ? 0 : d_n_p⁻_dt / (H * n_p⁻)
    du[10] = iszero(n_n̄) ? 0 : d_n_n̄_dt / (H * n_n̄)

    return du
end

@everywhere function magic(m_PBH, β_PBH;
    BITS::Int=BITS, log_m_PBH_evaporated_ratio::Number=20, num_points::Int=10000,
    dump_flag::Bool=false, dump_num_points::Int=100,
    hadrons_output_flag::Bool=false
)
    dump_flag && @assert dump_num_points <= num_points
    dump_indices = dump_flag ? (Int ∘ round).(1:((num_points - 1) / (dump_num_points - 1)):num_points) : nothing

    a_f = ArbFloat(1; bits=BITS)
    t_f = t_PBH_formation(m_PBH)
    H_f = inv(2 * t_f)
    ρ_SM_f = 3 * NU.M_Pl^2 * H_f^2
    T_SM_f = from_ρ_to_T(ρ_SM_f)
    ρ_PBH_f = β_PBH * ρ_SM_f
    n_PBH_f = ρ_PBH_f / m_PBH
    Xₙ_f = inv(1 + exp(Q / T_SM_f))

    a_end = 10 * cbrt(Nᵨ(T_SM_f) * a_f^3 * T_SM_f^3 / (Nᵨ(T_nuc) * T_nuc^3))

    n_hadron_f = 1e-60 * 2 * ζ₃ * T_SM_f^3 / π^2

    # log_m_PBH_evaporated_in_EU = (log ∘ EUval)(EU, m_PBH) - log_m_PBH_evaporated_ratio
    log_m_PBH_evaporated_in_EU = max((log ∘ EUval)(EU, m_PBH) - log_m_PBH_evaporated_ratio, (log ∘ EUval)(EU, NU.m_Pl))

    evolution_problem = ODEProblem(evolution_system!,
        map(log ∘ (v -> EUval(EU, v)),
            [t_f, ρ_SM_f, m_PBH, Xₙ_f,
                n_hadron_f, n_hadron_f, n_hadron_f, n_hadron_f, n_hadron_f, n_hadron_f]
        ),
        (log(a_f), log(a_end)),
        (a_f, n_PBH_f, log_m_PBH_evaporated_in_EU)
    )
    evolution_solution = solve(evolution_problem, AutoTsit5(Rosenbrock23()))

    a_list = geomspace(a_f, a_end, num_points)
    results_list = (evolution_solution ∘ log).(a_list)

    t_list = map((v -> EU(v, -1)) ∘ exp ∘ (results -> results[1]), results_list)
    ρ_SM_list = map((v -> EU(v, 4)) ∘ exp ∘ (results -> results[2]), results_list)
    m_PBH_list = map((v -> EU(v, 1)) ∘ exp ∘ (results -> results[3]), results_list)
    n_PBH_list = n_PBH_f .* (a_f ./ a_list).^3
    Xₙ_list = map(exp ∘ (results -> results[4]), results_list)
    n_π⁻_list = map((v -> EU(v, 3)) ∘ exp ∘ (results -> results[5]), results_list)
    n_π⁺_list = map((v -> EU(v, 3)) ∘ exp ∘ (results -> results[6]), results_list)
    n_K⁻_list = map((v -> EU(v, 3)) ∘ exp ∘ (results -> results[7]), results_list)
    n_K⁰ᴸ_list = map((v -> EU(v, 3)) ∘ exp ∘ (results -> results[8]), results_list)
    n_p⁻_list = map((v -> EU(v, 3)) ∘ exp ∘ (results -> results[9]), results_list)
    n_n̄_list = map((v -> EU(v, 3)) ∘ exp ∘ (results -> results[10]), results_list)

    first_evaporated_index = findfirst(≤(EU(exp(log_m_PBH_evaporated_in_EU), 1)), m_PBH_list)
    isnothing(first_evaporated_index) || for ii ∈ first_evaporated_index:length(n_PBH_list)
        n_PBH_list[ii] = zero(n_PBH_list[ii])
    end

    # ρ_PBH_list = m_PBH_list .* n_PBH_list
    T_SM_list = from_ρ_to_T.(ρ_SM_list)

    # ρ_γ_list = (π^2 / 30) * 2 * T_SM_list.^4

    # ρ_total_list = ρ_SM_list + ρ_PBH_list

    Yₚ = begin
        tmp_perm = sortperm(Q ./ T_SM_list)
        Xₙ_T_interpolation_SBBN = LinearInterpolation(Xₙ_list[tmp_perm], Q ./ T_SM_list[tmp_perm]; extrapolation=ExtrapolationType.Linear, cache_parameters=true)
        Xₙ_nuc = Xₙ_T_interpolation_SBBN(Q / T_nuc)
        2 * Xₙ_nuc / (1 - Xₙ_nuc)
    end

    dump_flag && jldopen(joinpath(dump_data_directory, "dump_$(cfmt("%.2e", m_PBH / NU.g))gram_beta$(cfmt("%.2e", β_PBH)).jld2"), "w+") do io
        write(io, "a_list", Float64.(a_list[dump_indices]))
        write(io, "t_list [sec]", Float64.(t_list[dump_indices] ./ NU.s))
        write(io, "ρ_SM_list [GeV^4]", (Float64 ∘ EUval).(GeV, ρ_SM_list[dump_indices]))
        write(io, "m_PBH_list [gram]", Float64.(m_PBH_list[dump_indices] ./ NU.g))
        write(io, "n_PBH_list [cm^-3]", Float64.(n_PBH_list[dump_indices] .* (1e-2 * NU.m)^3))
        write(io, "Xₙ_list", Float64.(Xₙ_list[dump_indices]))
        write(io, "T_SM_list [GeV]", (Float64 ∘ EUval).(GeV, T_SM_list[dump_indices]))
        write(io, "Yₚ", Float64(Yₚ))
        if hadrons_output_flag
            write(io, "n_π⁻_list [cm^-3]", Float64.(n_π⁻_list[dump_indices] .* (1e-2 * NU.m)^3))
            write(io, "n_π⁺_list [cm^-3]", Float64.(n_π⁺_list[dump_indices] .* (1e-2 * NU.m)^3))
            write(io, "n_K⁻_list [cm^-3]", Float64.(n_K⁻_list[dump_indices] .* (1e-2 * NU.m)^3))
            write(io, "n_K⁰ᴸ_list [cm^-3]", Float64.(n_K⁰ᴸ_list[dump_indices] .* (1e-2 * NU.m)^3))
            write(io, "n_p⁻_list [cm^-3]", Float64.(n_p⁻_list[dump_indices] .* (1e-2 * NU.m)^3))
            write(io, "n_n̄_list [cm^-3]", Float64.(n_n̄_list[dump_indices] .* (1e-2 * NU.m)^3))
        end
    end

    hadrons_output_flag &&
        return a_list, t_list, ρ_SM_list, m_PBH_list, n_PBH_list, Xₙ_list, Yₚ,
               n_π⁻_list, n_π⁺_list, n_K⁻_list, n_K⁰ᴸ_list,
               n_p⁻_list, n_n̄_list

    return a_list, t_list, ρ_SM_list, m_PBH_list, n_PBH_list, Xₙ_list, Yₚ
end

@info "Loading `main-scan-parameters.jl`"
include("main-scan-parameters.jl")

Yₚ_mat = pmap(params -> (last ∘ magic)(params...), Iterators.product(m_PBH_f_list, β_PBH_list))
χ²_mat = ((Yₚ_mat .- .245) ./ .003).^2
jldopen(joinpath(output_data_directory, "scanning.jld2"), "w+"; compress=true) do io
    io["m_PBH_list [gram]"] = Float64.(m_PBH_f_list ./ NU.g)
    io["β_PBH_list"] = Float64.(β_PBH_list)
    io["Y_P_mat"] = Float64.(Yₚ_mat)
    io["chi2_mat"] = Float64.(χ²_mat)
end

@info "Scanned Yₚ and saved to $(joinpath(dump_data_directory, "scanning.jld2"))."
