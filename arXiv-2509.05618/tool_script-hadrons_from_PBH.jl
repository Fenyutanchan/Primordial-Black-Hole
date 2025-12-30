# Copyright (c) 2025 Quan-feng WU <wuquanfeng@ihep.ac.cn>
# 
# This software is released under the MIT License.
# https://opensource.org/licenses/MIT

hadrons_from_PBH = readdlm(joinpath(output_data_directory, "hadrons_from_PBH.dat"); skipstart=1)
π_from_PBH_interpolation = LinearInterpolation(log.(hadrons_from_PBH[:, 2]), log.(hadrons_from_PBH[:, 1]); extrapolation=ExtrapolationType.Linear, cache_parameters=true)
K_from_PBH_interpolation = LinearInterpolation(log.(hadrons_from_PBH[:, 3]), log.(hadrons_from_PBH[:, 1]); extrapolation=ExtrapolationType.Linear, cache_parameters=true)
K⁰ᴸ_from_PBH_interpolation = LinearInterpolation(log.(hadrons_from_PBH[:, 4]), log.(hadrons_from_PBH[:, 1]); extrapolation=ExtrapolationType.Linear, cache_parameters=true)
proton_from_PBH_interpolation = LinearInterpolation(log.(hadrons_from_PBH[:, 5]), log.(hadrons_from_PBH[:, 1]); extrapolation=ExtrapolationType.Linear, cache_parameters=true)
neutron_from_PBH_interpolation = LinearInterpolation(log.(hadrons_from_PBH[:, 6]), log.(hadrons_from_PBH[:, 1]); extrapolation=ExtrapolationType.Linear, cache_parameters=true)

dN_over_dt_π(m_PBH) = (GeV ∘ exp ∘ π_from_PBH_interpolation ∘ log ∘ EUval)(GeV, m_PBH)
dN_over_dt_K(m_PBH) = (GeV ∘ exp ∘ K_from_PBH_interpolation ∘ log ∘ EUval)(GeV, m_PBH)
dN_over_dt_K⁰ᴸ(m_PBH) = (GeV ∘ exp ∘ K⁰ᴸ_from_PBH_interpolation ∘ log ∘ EUval)(GeV, m_PBH)
dN_over_dt_proton(m_PBH) = (GeV ∘ exp ∘ proton_from_PBH_interpolation ∘ log ∘ EUval)(GeV, m_PBH)
dN_over_dt_neutron(m_PBH) = (GeV ∘ exp ∘ neutron_from_PBH_interpolation ∘ log ∘ EUval)(GeV, m_PBH)
