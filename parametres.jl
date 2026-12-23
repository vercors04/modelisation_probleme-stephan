# Paramètres du projet (modifiables)
# Roche : valeurs de l'exercice 5, kappa = 1e-6 m2.s-1

# Paramètres physiques
L         = 100.0     # profondeur du domaine [m]
k_roche   = 3.0       # conductivité thermique [W.m-1.K-1]
rho_roche = 3000.0    # masse volumique de la roche [kg.m-3]
cp_roche  = 1000.0    # capacité thermique de la roche [J.kg-1.K-1]
rho_w     = 1000.0    # masse volumique de l'eau [kg.m-3]
Lf        = 334e3     # chaleur latente de fusion de la glace [J.kg-1]
phi       = 0.05      # porosité

# Validation (parties 1 et 2)
Tinit     = -2.0      # température initiale [°C]
Ts        = 1.0       # température en surface [°C]

# Dégel saisonnier (parties 3, 4 et 5)
Tmoy      = -2.0      # température moyenne en surface, et initiale [°C]
A         = 8.0       # amplitude des saisons [°C]
n_annees  = 10        # durée simulée [ans]
n_jours   = 365       # nombre de jours par an

# Paramètres numériques
nz        = 1001      # nombre de points
facteur   = 0.4       # s = kappa*dt/dz^2 < 0.5

# Grille et pas de temps
an    = 365.25 * 24 * 3600                 # 1 an [s]
z     = LinRange(0, L, nz)                 # profondeur [m]
dz    = L / (nz - 1)                       # pas d'espace [m]
kappa = k_roche / (rho_roche * cp_roche)   # diffusivité thermique [m2.s-1]
dt    = facteur * dz^2 / kappa             # pas de temps [s]
Lvol  = phi * rho_w * Lf                   # chaleur latente par m3 de roche [J.m-3]

# Pas de temps pour les saisons : nombre entier de pas par jour
jour       = an / n_jours                  # 1 jour [s]
nt_jour    = ceil(Int, jour / dt)          # nombre de pas par jour
dt_saisons = jour / nt_jour                # pas de temps [s]

# Propriétés de la roche en chaque point
k      = fill(k_roche, nz)                 # [W.m-1.K-1]
rho_cp = fill(rho_roche * cp_roche, nz)    # [J.m-3.K-1]

# Figures : épaisseur des traits et dossier
default(linewidth = 2)
figures = "$(@__DIR__)/figures"            # dossier des figures
mkpath(figures)

println("dz = ", dz, " m ; dt = ", round(dt / 3600, digits = 2), " h ; dt saisons = ",
        round(dt_saisons / 3600, digits = 2), " h")
