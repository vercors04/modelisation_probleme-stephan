# Méthode de l'enthalpie 1D, schéma explicite
#
# Equation de la chaleur 1D avec fonte de la glace :
#   rho*Cp * dT/dt = d/dz( k * dT/dz ) + Q,  Q = -Lvol * dtheta/dt
#   theta : fraction de glace fondue (0 = gelé, 1 = fondu)
#   Lvol = phi * rho_w * Lf : chaleur latente par m3 de roche [J.m-3]
# Avec l'enthalpie H = rho*Cp*T + Lvol*theta :
#   dH/dt = d/dz( k * dT/dz )
# Schéma explicite :
#   H[i]^(n+1) = H[i]^n + dt/dz^2 * ( kd*(T[i+1]^n - T[i]^n) - kg*(T[i]^n - T[i-1]^n) )
#   avec kg = k entre i-1 et i, kd = k entre i et i+1
# Surface : température imposée. Fond : flux nul.
# Stable si s = kappa*dt/dz^2 < 0.5

# Température T [°C] à partir de l'enthalpie H [J.m-3]
function temperature(H, rho_cp, Lvol)
    if H < 0                       # gelé
        return H/rho_cp
    elseif H <= Lvol               # la glace fond, T reste à 0 °C
        return 0.0
    else                           # dégelé
        return (H-Lvol) /(rho_cp)
    end
end

# Enthalpie H [J.m-3] à partir de la température T [°C]
# A 0 °C on prend theta = 0 (tout gelé)
function enthalpie(T, rho_cp, Lvol)
    if T <= 0                      # gelé, theta = 0
        return rho_cp * T
    else                           # dégelé, theta = 1
        return rho_cp * T + Lvol
    end
end

# Schéma explicite sur nt pas de temps, avec Ts en surface
# Renvoie H et T à la fin
function enthalpieExplicite(H0, k, rho_cp, Lvol, dz, dt, nt, Ts)
    nz    = length(H0)
    H     = copy(H0)
    H_new = copy(H0)
    T     = temperature.(H, rho_cp, Lvol)

    # Conductivité entre deux points (moyenne harmonique)
    k_demi = zeros(nz - 1)
    for i = 1:nz-1
        k_demi[i] = 2*k[i]*k[i+1] / (k[i] + k[i+1])
    end

    # Boucle en temps
    for n = 1:nt

        # Boucle en espace
        for i = 2:nz-1
            kg = k_demi[i-1]
            kd = k_demi[i]
            H_new[i] = H[i] + dt/dz^2 *(kd*(T[i+1] -T[i]) - kg*(T[i] - T[i-1]))
        end

        # Surface : température imposée
        H_new[1] = enthalpie(Ts, rho_cp[1], Lvol)

        # Fond : flux nul, bilan sur une demi-maille
        H_new[nz] = H[nz] - 2*dt/dz^2 * k_demi[nz-1]*(T[nz] - T[nz-1])

        # Mise à jour de H, puis de T
        H .= H_new
        T .= temperature.(H, rho_cp, Lvol)
    end
    return H, T
end

# Profondeur du front de dégel [m] : épaisseur de glace fondue
# Demi-maille pour les points z = 0 et z = L
function positionFront(H, Lvol, dz)
    theta = clamp.(H ./ Lvol, 0.0, 1.0)
    return dz * (sum(theta) - 0.5*theta[1] - 0.5*theta[end])
end
