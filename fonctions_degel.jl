# Fonctions pour le dégel saisonnier (parties 3, 4 et 5)

# Profondeur de dégel [m] : point dégelé le plus bas
# (positionFront ne marche plus quand la surface regèle en hiver)
function profondeurDegel(H, T, Lvol, z, dz)
    i = findlast(H .> 0)                       # indice du point dégelé le plus bas
    if i === nothing
        return 0.0                             # tout est gelé
    elseif Lvol > 0
        theta = min(H[i] / Lvol, 1.0)
        return z[i] - dz/2 + theta*dz          # avec glace : + la partie fondue de la maille
    else
        return z[i] + dz * T[i] / (T[i] - T[i+1])   # sans glace : T = 0 entre i et i+1
    end
end

# Dégel maximal de chaque année [m]
function maximumAnnuel(degel, n_jours)
    n = div(length(degel), n_jours)            # nombre d'années
    return [maximum(degel[(a-1)*n_jours+1 : a*n_jours]) for a = 1:n]
end

# Simulation avec les saisons, jour par jour
#   Ts(t) = Tmoy + A*sin(2*pi*t/an) + ecart
# ecart : température ajoutée en surface chaque jour [°C] (0 par défaut)
# Renvoie le dégel de chaque jour [m] et les températures de la dernière année [°C]
function simulationSaisons(Lvol, k, rho_cp, z, dz, dt, nt_jour, n_jours, n_annees, Tmoy, A,
                            ecart = zeros(n_jours * n_annees))
    # Condition initiale : Tmoy partout
    H     = enthalpie.(fill(Tmoy, length(z)), rho_cp, Lvol)
    degel = zeros(n_jours * n_annees)
    T_an  = zeros(length(z), n_jours)

    # Boucle sur les jours
    for j = 1:n_jours*n_annees
        Ts   = Tmoy + A*sin(2*pi * (j - 0.5) / n_jours) + ecart[j]   # température en surface au milieu du jour j
        H, T = enthalpieExplicite(H, k, rho_cp, Lvol, dz, dt, nt_jour, Ts)
        degel[j] = profondeurDegel(H, T, Lvol, z, dz)

        # Températures de la dernière année
        if j > n_jours*(n_annees - 1)
            T_an[:, j - n_jours*(n_annees - 1)] = T
        end
    end
    return degel, T_an
end
