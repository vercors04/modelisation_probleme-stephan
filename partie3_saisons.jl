# Partie 3 - Modèle de référence : dégel saisonnier, avec et sans chaleur latente
#
# Roche à Tmoy partout au départ, et en surface :
#   Ts(t) = Tmoy + A*sin(2*pi*t/an)
# Solution exacte sans chaleur latente, avec d = sqrt(kappa*an/pi) :
#   T(z,t) = Tmoy + A * exp(-z/d) * sin(2*pi*t/an - z/d)
#   dégel maximal = d * log(-A/Tmoy)

using Plots
include("parametres.jl")
include("enthalpie.jl")
include("fonctions_degel.jl")

# Simulations avec (L) et sans (0) chaleur latente
degel_L, T_L = simulationSaisons(Lvol, k, rho_cp, z, dz, dt_saisons, nt_jour, n_jours, n_annees, Tmoy, A)
degel_0, T_0 = simulationSaisons(0.0,  k, rho_cp, z, dz, dt_saisons, nt_jour, n_jours, n_annees, Tmoy, A)

# Comparaison à la solution exacte sans chaleur latente, dernière année
d       = sqrt(kappa * an / pi)                # profondeur de pénétration [m]
t_an    = (1:n_jours) ./ n_jours               # temps [ans]
T_exact = [Tmoy + A*exp(-zi/d)*sin(2*pi*t - zi/d) for zi in z, t in t_an]
z_exact = d * log(-A/Tmoy)                     # dégel maximal exact [m]
println("Sans chaleur latente : erreur max = ", round(maximum(abs.(T_0 .- T_exact)[2:end, :]), digits = 3), " C")

# Dégel maximal de chaque année
max_L = maximumAnnuel(degel_L, n_jours)
max_0 = maximumAnnuel(degel_0, n_jours)
println("Degel maximal, derniere annee : avec = ", round(max_L[end], digits = 2), " m ; sans = ",
        round(max_0[end], digits = 2), " m ; exact sans = ", round(z_exact, digits = 2), " m")
println("Ecart entre les deux dernieres annees : avec = ", round(abs(max_L[end] - max_L[end-1]), digits = 4),
        " m ; sans = ", round(abs(max_0[end] - max_0[end-1]), digits = 4), " m")

# Figure 3 : profondeur de dégel, dernière année
fin = n_jours*(n_annees - 1)+1 : n_jours*n_annees
p3 = plot(t_an .* 12, degel_L[fin], yflip = true, color = :red, label = "Avec chaleur latente", legend = :bottomleft,
          xlabel = "Temps [mois]", ylabel = "Profondeur de degel [m]", title = "Degel saisonnier")
plot!(t_an .* 12, degel_0[fin], color = :blue, label = "Sans chaleur latente")
display(p3)
savefig(p3, "$figures/fig3_degel_saisonnier.pdf")

# Figure 4 : températures min et max, dernière année
p4 = plot(maximum(T_L, dims = 2), z, yflip = true, ylims = (0, 20), color = :red, label = "Avec chaleur latente",
          legend = :bottomright, xlabel = "Temperature [C]", ylabel = "Profondeur z [m]", title = "Temperatures min et max")
plot!(minimum(T_L, dims = 2), z, color = :red, label = "")
plot!(maximum(T_0, dims = 2), z, color = :blue, label = "Sans chaleur latente")
plot!(minimum(T_0, dims = 2), z, color = :blue, label = "")
plot!(Tmoy .+ A.*exp.(-z./d), z, color = :black, linestyle = :dot, label = "Solution exacte (sans)")
plot!(Tmoy .- A.*exp.(-z./d), z, color = :black, linestyle = :dot, label = "")
display(p4)
savefig(p4, "$figures/fig4_temperatures_extremes.pdf")
