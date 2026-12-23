# Partie 1 - Vérification sans chaleur latente
#
# Roche à Tinit partout, surface à Ts, Lvol = 0.
# Solution analytique (exercice 1) :
#   T(z,t) = Tinit + (Ts - Tinit) * erfc( z / (2*sqrt(kappa*t)) )
# Valable en domaine infini : temps court (0.1 an), la chaleur n'arrive pas au fond.

using Plots
using SpecialFunctions
include("parametres.jl")
include("enthalpie.jl")

# Durée du test
t_test_ans = 0.1                               # durée [ans]
nt_test    = ceil(Int, t_test_ans * an / dt)   # nombre de pas de temps
t_test     = nt_test * dt                      # temps simulé [s]

# Condition initiale
H0_test = enthalpie.(fill(Tinit, nz), rho_cp, 0.0)

# Solution numérique
H_test, T_test = enthalpieExplicite(H0_test, k, rho_cp, 0.0, dz, dt, nt_test, Ts)

# Solution analytique et erreur
T_ana = Tinit .+ (Ts - Tinit).*erfc.(z./(2*sqrt(kappa*t_test)))

println("Partie 1 : erreur max = ", maximum(abs.(T_test .- T_ana)), " C")

# Affichage
p1 = plot(T_test, z, yflip = true, ylims = (0, 10), label = "Numerique (Lvol = 0)", legend = :bottomright,
          xlabel = "Temperature [C]", ylabel = "Profondeur z [m]", title = "Sans chaleur latente, 37 jours")
plot!(T_ana, z, linestyle = :dot, color = :black, label = "Solution exacte (erfc)")
display(p1)
savefig(p1, "$figures/fig1_verification_sans_chaleur_latente.pdf")
