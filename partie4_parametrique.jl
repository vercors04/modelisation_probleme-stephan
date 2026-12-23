# Partie 4 - Etude paramétrique du dégel maximal
#
# On change un seul paramètre à la fois :
#   - la porosité phi, donc la quantité de glace
#   - la conductivité k de la roche

using Plots
include("parametres.jl")
include("enthalpie.jl")
include("fonctions_degel.jl")

# Dégel maximal de la dernière année [m] pour une porosité phi_v et une conductivité k_v
function degelMaximal(phi_v, k_v)
    Lvol_v    = phi_v * rho_w * Lf
    kappa_v   = k_v / (rho_roche * cp_roche)
    nt_jour_v = ceil(Int, jour / (facteur * dz^2 / kappa_v))   # s dépend de k
    dt_v      = jour / nt_jour_v
    degel, T  = simulationSaisons(Lvol_v, fill(k_v, nz), rho_cp, z, dz, dt_v, nt_jour_v,
                                   n_jours, n_annees, Tmoy, A)
    return maximum(degel[end-n_jours+1:end])
end

# Valeurs testées
phi_test = [0.0, 0.01, 0.02, 0.03, 0.05, 0.075, 0.10]   # porosité
k_test   = [2.0, 2.5, 3.0, 3.5, 4.0]                    # conductivité [W.m-1.K-1]

# Effet de la porosité
degel_phi = zeros(length(phi_test))
for i = 1:length(phi_test)
    degel_phi[i] = degelMaximal(phi_test[i], k_roche)
    println("phi = ", phi_test[i], " : degel maximal = ", round(degel_phi[i], digits = 2), " m")
end

# Effet de la conductivité, avec et sans glace
degel_k  = zeros(length(k_test))
degel_k0 = zeros(length(k_test))
for i = 1:length(k_test)
    degel_k[i]  = degelMaximal(phi, k_test[i])
    degel_k0[i] = degelMaximal(0.0, k_test[i])
    println("k = ", k_test[i], " W/m/K : degel maximal avec glace = ", round(degel_k[i], digits = 2),
            " m ; sans = ", round(degel_k0[i], digits = 2), " m")
end

# Figure 5 : effet de la porosité
p5 = plot(phi_test .* 100, degel_phi, yflip = true, ylims = (0, 5), color = :red, marker = :circle, legend = false,
          xlabel = "Porosite [%]", ylabel = "Degel maximal [m]", title = "Effet de la porosite")
display(p5)
savefig(p5, "$figures/fig5_porosite.pdf")
