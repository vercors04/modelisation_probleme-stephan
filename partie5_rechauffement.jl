# Partie 5 - Application : canicule et réchauffement
#
# Années 1 à 10 : modèle de référence, pour que le dégel se stabilise.
# Années 11 à 20 : on ajoute un écart à la température de surface.
#   - canicule : +5 °C pendant 30 jours, l'été de l'année 11
#   - réchauffement : +0.05 °C par an, avec des années plus chaudes ou plus froides

using Plots
include("parametres.jl")
include("enthalpie.jl")
include("fonctions_degel.jl")

# Paramètres des deux cas
n_total     = 20       # durée simulée [ans]
dT_canicule = 5.0      # écart pendant la canicule [°C]
j_debut     = 76       # premier jour de la canicule (Ts est maximale au jour 91)
duree       = 30       # durée de la canicule [jours]
tendance    = 0.05     # réchauffement par an [°C]
variation   = [0.1, 0.4, -0.5, 0.3, -0.3, 0.3, -0.6, 0.2, 0.4, -0.3]   # écart en plus pour les années 11 à 20 [°C]

# Ecart de température de chaque jour [°C]
ecart_can  = zeros(n_jours * n_total)
ecart_rech = zeros(n_jours * n_total)
debut = n_annees*n_jours + j_debut
ecart_can[debut : debut+duree-1] .= dT_canicule
for a = n_annees+1:n_total
    ecart_rech[(a-1)*n_jours+1 : a*n_jours] .= tendance * (a - n_annees) + variation[a - n_annees]
end

# Dégel de chaque jour [m] pour un écart donné
function degelScenario(Lvol_v, ecart)
    degel, T = simulationSaisons(Lvol_v, k, rho_cp, z, dz, dt_saisons, nt_jour, n_jours, n_total, Tmoy, A, ecart)
    return degel
end

# Simulations avec (L) et sans (0) chaleur latente
degel_can  = degelScenario(Lvol, ecart_can)
max_can_L  = maximumAnnuel(degel_can, n_jours)
max_can_0  = maximumAnnuel(degelScenario(0.0, ecart_can), n_jours)
max_rech_L = maximumAnnuel(degelScenario(Lvol, ecart_rech), n_jours)
max_rech_0 = maximumAnnuel(degelScenario(0.0, ecart_rech), n_jours)

# Résultats
println("Degel maximal de chaque annee [m], a partir de l'annee ", n_annees)
println("  canicule, avec glace      : ", round.(max_can_L[n_annees:end], digits = 2))
println("  canicule, sans glace      : ", round.(max_can_0[n_annees:end], digits = 2))
println("  rechauffement, avec glace : ", round.(max_rech_L[n_annees:end], digits = 2))
println("  rechauffement, sans glace : ", round.(max_rech_0[n_annees:end], digits = 2))

# Figure 6 : année 10 (normale) et année 11 (canicule), avec glace
mois = (1:n_jours) ./ n_jours .* 12
p6 = plot(mois, degel_can[(n_annees-1)*n_jours+1 : n_annees*n_jours], yflip = true, color = :red, label = "Normale",
          legend = :right, xlabel = "Temps [mois]", ylabel = "Profondeur de degel [m]", title = "Effet d'une canicule")
plot!(mois, degel_can[n_annees*n_jours+1 : (n_annees+1)*n_jours], color = :black, label = "Canicule")
display(p6)
savefig(p6, "$figures/fig6_canicule.pdf")

# Figure 7 : dégel maximal de chaque année
p7 = plot(1:n_total, max_rech_L, yflip = true, color = :red, marker = :circle, label = "Avec chaleur latente",
          legend = :left, xlabel = "Annee", ylabel = "Degel maximal [m]", title = "Effet d'un rechauffement")
plot!(1:n_total, max_rech_0, color = :blue, marker = :circle, label = "Sans chaleur latente")
vline!([n_annees], color = :black, linestyle = :dash, label = "Debut du rechauffement")
display(p7)
savefig(p7, "$figures/fig7_rechauffement.pdf")
