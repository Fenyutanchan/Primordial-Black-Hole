# Copyright (c) 2025 Quan-feng WU <wuquanfeng@ihep.ac.cn>
# 
# This software is released under the MIT License.
# https://opensource.org/licenses/MIT

using SpecialFunctions
using NaturalUnits

sqrt2 = sqrt(2)
ζ₃ = zeta(3)

EU = GeV
NU = NaturalUnit(EU)
BITS = 100

G_F = GeV(1.1663788e-5, -2) # Fermi constant
M_W = GeV(80.4335)
M_Z = GeV(91.1880)
m_e = MeV(0.51099895000)
m_μ = MeV(105.6583755)
Λ_QCD = MeV(200)
m_p = MeV(938.27208816)
m_n = MeV(939.5654205)
τ_n = 878.4 * NU.s
m_c = GeV(1.2730)
m_τ = MeV(1776.93)
m_b = GeV(4.183)

m_π = MeV(139.57039)
τ_π = 2.6033e-8 * NU.s
m_π0 = MeV(134.9768)
τ_π0 = 8.43e-17 * NU.s

m_K = MeV(493.677)
m_K0 = MeV(497.611)

f_π = MeV(130.2)
f_K = MeV(155.7)

V_ud = 0.97367
V_us = 0.22431

λ(x, y, z) = x^2 + y^2 + z^2 - 2 * x * y - 2 * y * z - 2 * z * x

Q = m_n - m_p
α_EM = inv(137.035999084)
η_B = 6.1e-10
cubic_meter_per_second = NU.m^3 / NU.s
barn = 1e-28 * NU.m^2
mbarn = 1e-3 * barn
T_nuc = MeV(0.078185270688319950)
# T_nuc = MeV(0.07612105457906148)

Γ_π⁻ = Γ_π⁺ = inv(τ_π) # 3.8e7 / NU.s
Γ_K⁻ = 8.1e7 / NU.s
Γ_K⁰ᴸ = 2.0e7 / NU.s

function Fc(T::EnergyUnit, mₕ::EnergyUnit)
    vₑ = sqrt(T / mₕ) + sqrt(T / m_p)
    x = 2 * π * α_EM / vₑ
    return x / (1 - exp(-x))
end
Fc_π⁻(T) = Fc(T, m_π)
Fc_K⁻(T) = Fc(T, m_K)

function Fc_NR(T::EnergyUnit, mᵢ::EnergyUnit)
    μᵢ = m_p * mᵢ / (m_p + mᵢ) # reduced mass in NR limit
    ξ = α_EM * sqrt(μᵢ / (2 * T))
    return (2 * π * ξ) / (1 - exp(-2 * π * ξ))
end
Fc_NR_π⁻(T) = Fc_NR(T, m_π)
Fc_NR_K⁻(T) = Fc_NR(T, m_K)

# σv_π⁻_pTOn(T) = 4.3e-23 * Fc_π⁻(T) * cubic_meter_per_second
# σv_π⁺_nTOp(T) = (4.3e-23 / 0.9) * cubic_meter_per_second
# σv_K⁻_pTOn(T) = 9.6e-22 * Fc_K⁻(T) * cubic_meter_per_second
# σv_K⁻_nTOp(T) = (9.6e-22 / 2.46) * cubic_meter_per_second
# σv_K⁰ᴸ_pTOn(T) = 1.95e-22 * cubic_meter_per_second
# σv_K⁰ᴸ_nTOp(T) = (1.95e-22 / 0.41) * cubic_meter_per_second

# from [Kohri:2001jx-arXiv:astro-ph/0103411v2]
σv_π⁺_nTOp(T) = 1.7mbarn
σv_π⁻_pTOn(T) = 1.5mbarn * Fc_π⁻(T)

σv_K⁻_nTOp(T) = 26mbarn
σv_K⁻_nTOn(T) = 34mbarn
σv_K⁻_pTOn(T) = 31mbarn * Fc_K⁻(T)
σv_K⁻_pTOp(T) = 14.5mbarn * Fc_K⁻(T)

σv_nn̄_nTOn(T) = 37mbarn
σv_nn̄_pTOn(T) = 28mbarn
σv_pp⁻_nTOp(T) = 28mbarn
σv_pp⁻_pTOp(T) = 37mbarn

# from [Kohri:1999ex-arXiv:astro-ph/9908160]
σv_K⁰ᴸ_nTOp(T) = 7mbarn
σv_K⁰ᴸ_nTOn(T) = 10mbarn
σv_K⁰ᴸ_pTOn(T) = 7mbarn
σv_K⁰ᴸ_pTOp(T) = 10mbarn

# PBH parameters
γ_PBH = inv(3 * sqrt(3))

N_BH(T_BH) = (27 / 4) * Nᵨ(T_BH) / (30720 * π)
T_BH(m_BH) = NU.M_Pl^2 / m_BH
t_PBH_formation(m_PBH) = m_PBH / (γ_PBH * NU.m_Pl^2)
