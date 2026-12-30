# Dégel du permafrost : problème de Stefan et méthode de l'enthalpie

Simulation en Julia du dégel d'une paroi rocheuse gelée (permafrost), en 1D.
La glace dans les pores de la roche consomme de la chaleur quand elle fond
(chaleur latente) : c'est le problème de Stefan. Le code compare le dégel
avec et sans glace, puis teste l'effet de la porosité, d'une canicule et d'un
réchauffement.

## Modèle

Équation de la chaleur en 1D (z = profondeur), avec la fonte de la glace :

```math
\rho C_p \frac{\partial T}{\partial t}
= \frac{\partial}{\partial z}\left( k \frac{\partial T}{\partial z} \right)
- L_{vol} \frac{\partial \theta}{\partial t},
\qquad L_{vol} = \phi \, \rho_w \, L_f
```

avec $\theta$ la fraction de glace fondue et $\phi$ la porosité.
Avec l'enthalpie $H = \rho C_p T + L_{vol} \theta$, on obtient :

```math
\frac{\partial H}{\partial t}
= \frac{\partial}{\partial z}\left( k \frac{\partial T}{\partial z} \right)
```

- On calcule $H$ avec un schéma explicite (différences finies), puis $T$ à
  partir de $H$. La glace fond exactement à 0 °C.
- Le schéma est stable si $s = \kappa \Delta t / \Delta z^2 < 0.5$.
- Domaine de 100 m : température imposée en surface, flux nul au fond.

## Fichiers

| Fichier | Rôle |
|---|---|
| `parametres.jl` | tous les paramètres (roche, glace, températures, grille, pas de temps) |
| `enthalpie.jl` | méthode de l'enthalpie : T(H), H(T), schéma explicite, position du front |
| `fonctions_degel.jl` | fonctions pour les saisons : profondeur de dégel, maximum annuel, simulation jour par jour |
| `partie1_verification.jl` | test sans chaleur latente, comparé à la solution erfc |
| `partie2_neumann.jl` | test avec chaleur latente, comparé à la solution de Neumann (pour dz et dz/2) |
| `partie3_saisons.jl` | dégel saisonnier avec et sans glace, comparé à la solution exacte sans glace |
| `partie4_parametrique.jl` | effet de la porosité et de la conductivité |
| `partie5_rechauffement.jl` | canicule et réchauffement sur 10 ans |

## Lancer le code

Installer les packages une seule fois (dans le REPL Julia, taper `]` puis) :

```
add Plots SpecialFunctions
```

Chaque script `partieN` marche seul : il charge lui-même les fichiers communs.
Il faut seulement garder tous les fichiers dans le même dossier.

```julia
include("partie1_verification.jl")
```

Ou dans VS Code (extension Julia) : `Ctrl+Shift+P`, puis "Julia: Execute File in REPL".

Les résultats s'affichent dans le terminal, et les figures sont enregistrées
dans le dossier `figures/` (créé automatiquement). Les parties 4 et 5 sont plus
longues, car elles font plusieurs simulations de 10 ou 20 ans.

## Paramètres

Les paramètres sont dans `parametres.jl` : porosité `phi`, température moyenne
`Tmoy` et amplitude `A` des saisons, durée `n_annees`, nombre de points `nz`,
`facteur` (doit rester < 0.5). Les valeurs de la canicule et du réchauffement
sont au début de `partie5_rechauffement.jl`.

## Résultats principaux (paramètres par défaut)

- Validation : erreur de 5e-4 °C sans chaleur latente, et erreur maximale de
  1.6 mm sur le front de dégel par rapport à la solution de Neumann.
- Saisons (surface entre -10 °C et 6 °C) : dégel maximal de 2.96 m avec 5 % de
  glace, contre 4.41 m sans glace, soit un tiers de moins.
- Porosité : le dégel maximal passe de 4.41 m (0 %) à 2.39 m (10 %).
- Canicule (+5 °C pendant 30 jours) : le dégel passe de 2.96 m à 3.38 m avec la
  glace, et de 4.41 m à 5.06 m sans glace.

## Références

- D. L. Turcotte et G. Schubert, *Geodynamics*, 3e édition, Cambridge University
  Press, 2014, chapitre 4 (sections 4.14 et 4.18).
- C. Vuik, « Some historical notes about the Stefan problem », Delft University
  of Technology, 1993.
- A. Legay, F. Magnin et L. Ravanel, « Rock temperature prior to failure:
  Analysis of 209 rockfall events in the Mont Blanc massif », *Permafrost and
  Periglacial Processes*, 32(3), 520–536, 2021.
- S. Westermann et al., « The CryoGrid community model (version 1.0) »,
  *Geoscientific Model Development*, 16, 2607–2647, 2023.
