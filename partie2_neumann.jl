# Partie 2 - Vérification avec chaleur latente (solution de Neumann)
#
# Roche à 0 °C, toute gelée (H = 0), surface à Ts > 0.
# Solution exacte :
#   z_f(t) = 2 * lambda * sqrt(kappa*t)
#   lambda * exp(lambda^2) * erf(lambda) = St / sqrt(pi)
#   avec St = rho*Cp*Ts / Lvol (nombre de Stefan)
# On compare le front pour dz et dz/2.

using Plots
using SpecialFunctions
include("parametres.jl")
include("enthalpie.jl")

# Calcul de lambda par dichotomie entre 0 et 2
function lambdaNeumann(St)
    a = 0.0                        # borne gauche
    b = 2.0                        # borne droite
    for iter = 1:60
        m = (a + b) / 2
        if m*exp(m^2)*erf(m)- St/sqrt(pi)<0
            a = m                  # lambda est entre m et b
        else
            b = m                  # lambda est entre a et m
        end
    end
    return (a + b) / 2
end

# Front numérique et front exact pour une grille de nz_v points
# Renvoie les temps [s], les deux fronts [m] et l'erreur maximale [m]
function validationNeumann(nz_v, L, k_roche, rho_cp_roche, Lvol, Ts, facteur, t_fin, nsorties)
    # Grille et pas de temps
    dz_v    = L / (nz_v - 1)
    kappa_v = k_roche / rho_cp_roche
    dt_v    = facteur * dz_v^2 / kappa_v
    k_v     = fill(k_roche, nz_v)
    rc_v    = fill(rho_cp_roche, nz_v)

    nt_total  = ceil(Int, t_fin / dt_v)   # nombre total de pas
    nt_sortie = div(nt_total, nsorties)   # pas entre deux mesures (arrondi vers le bas)

    # Condition initiale : tout est gelé à 0 °C
    H      = zeros(nz_v)
    temps  = zeros(nsorties)
    zf_num = zeros(nsorties)

    # On mesure le front nsorties fois
    for m = 1:nsorties
        H, T = enthalpieExplicite(H, k_v, rc_v, Lvol, dz_v, dt_v, nt_sortie, Ts)
        temps[m]  = m * nt_sortie * dt_v
        zf_num[m] = positionFront(H, Lvol, dz_v)
    end

    # Solution exacte aux mêmes temps
    St     = rho_cp_roche * Ts / Lvol
    lambda = lambdaNeumann(St)
    zf_ana = 2 .*lambda.*sqrt.(kappa_v .* temps)
    erreur = maximum(abs.(zf_num .- zf_ana))
    return temps, zf_num, zf_ana, erreur
end

# Paramètres du test
t_fin_ans = 5.0       # durée [ans]
nsorties  = 50        # nombre de mesures du front

# Calcul pour dz, puis pour dz/2
temps1, zf_num1, zf_ana1, err1 = validationNeumann(nz, L, k_roche, rho_roche * cp_roche,
                                                    Lvol, Ts, facteur, t_fin_ans * an, nsorties)
temps2, zf_num2, zf_ana2, err2 = validationNeumann(2*nz - 1, L, k_roche, rho_roche * cp_roche,
                                                    Lvol, Ts, facteur, t_fin_ans * an, nsorties)

# Résultats
St = rho_roche * cp_roche * Ts / Lvol
println("Partie 2 : St = ", round(St, digits = 3), " ; lambda = ", round(lambdaNeumann(St), digits = 3))
println("Front a ", round(temps1[end] / an, digits = 2), " ans : numerique = ",
        round(zf_num1[end], digits = 3), " m ; exact = ", round(zf_ana1[end], digits = 3), " m")
println("Erreur max : dz = ", dz, " m -> ", err1, " m ; dz = ", dz / 2, " m -> ", err2, " m")
println("Rapport des erreurs : ", round(err1 / err2, digits = 1))

# Affichage
p2 = plot(temps1 ./ an, zf_ana1, yflip = true, color = :black, label = "Solution de Neumann", legend = :bottomleft,
          xlabel = "Temps [ans]", ylabel = "Profondeur du front z_f [m]", title = "Front de degel")
scatter!(temps1 ./ an, zf_num1, markersize = 3, label = "Numerique, dz = $(dz) m")
display(p2)
savefig(p2, "$figures/fig2_validation_neumann.pdf")
