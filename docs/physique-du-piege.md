# Physique du piege a ions de surface — formules de base et exemple

Ce document explique la physique utilisee par le package `electrode`, en partant
des formules de base de l'electrostatique, avec un exemple numerique complet.

## 1. Potentiel d'une charge (loi de Coulomb)

Toute charge q cree un potentiel scalaire :

    V(r) = (1 / 4*pi*eps0) * q / |r - r0|

avec eps0 = 8.854e-12 F/m. Le champ est E = -grad(V). Par superposition, un
ensemble d'electrodes a potentiel V = sum_i U_i * phi_i(r), ou phi_i est le
potentiel de l'electrode i portee a 1 V et les autres a 0.

## 2. Pourquoi une electrode planaire ne suit pas 1/r

Une electrode surfacique n'est pas une charge ponctuelle. Si le plan z=0 est un
conducteur porte au potentiel U (au-dessus, vide), le potentiel se calcule par
la methode des images ou la fonction de Green du plan. Resultat : le potentiel
d'une electrode polygonale uniforme s'exprime par la somme sur ses aretes d'un
terme en arctangente — la meme forme mathematique que la loi de Biot-Savart pour
un segment de fil fini (d'ou le nom « Biot-Savart-like » en electrostatique,
Oliveira & Miranda 2001) :

    contribution d'une arete = atan( z*(x1*y2 - y1*x2) / D ) / (4*pi)

La somme sur les aretes du polygone donne l'angle solide sous lequel on voit le
polygone (van Oosterom & Strackee 1983). Dans le code : `edge_potential_expr` et
`polygon_potential` dans `electrode/expressions.py`. C'est exact, sans maillage.

Approximation « pixel ponctuel » (PointPixelElectrode) : chaque petit pixel
d'aire a contribue comme un dipole : V = a*z / (2*pi*r^3).

Un plan de masse au-dessus (electrode « cover ») est pris en compte par une
serie de charges images tronquee (`cover_nmax`).

## 3. Le piege RF (piege de Paul) et le pseudo-potentiel

Une electrode RF soumise a U*cos(Omega*t) cree un champ alternatif. Le mouvement
rapide de l'ion est separe du mouvement lent (seculaire) : en moyenne, tout se
passe comme si l'ion voyait le pseudo-potentiel (ponderomoteur) :

    Psi(r) = q / (4*m*Omega^2) * |E_rf(r)|^2        avec E_rf = -U * grad(phi_rf)

Le mouvement dans chaque direction u suit l'equation de Mathieu :

    d2u/dtau^2 + (a - 2*q*cos(2*tau)) * u = 0,   tau = Omega*t/2

Pour q petit, l'ion est confine et oscille a la frequence seculaire
w = (q_param/2) * Omega. Le code calcule ces modes deux manieres :
`System.modes` (pseudo-potentiel + DC) et `System.mathieu` (equations de Mathieu) —
les deux doivent coincider (ils coincident dans nos tests).

## 4. Confinement DC et frequences du piege

Les electrodes DC ajoutent un potentiel V_dc. Le centre du piege est le point
ou grad(V_dc + Psi) = 0 (minimum). Les frequences propres viennent du hessien :

    w_i^2 = (q/m) * d2(V_dc + Psi)/dx_i^2      au centre du piege

Le code calcule les derivees analytiquement jusqu'a l'ordre 5
(`derivative` dans `expressions.py`), d'ou `System.minimum`, `System.saddle`,
`System.modes` dans `electrode/system.py`.

## 5. Exemple numerique complet : piege five-wire, ion Mg-25

Geometrie : 5 fils (tutoriel `examples/tutorial.py`), echelle l = 30 um,
U_rf = 20 V a f = 100 MHz, ion 25Mg+ (m = 25 u, q = e).

Resultats obtenus avec `trap_agent.py` (les deux methodes, pseudo-potentiel et
Mathieu, donnent les memes valeurs) :

    centre du piege        : z = 25.08 um au-dessus de la surface
    frequence axiale (x)   : 33.1 kHz
    frequences radiales    : 6.23 MHz (z) et 6.27 MHz (y)
    mouvement borne (Mathieu) : oui

Le piège est donc un piege lineaire : fort confinement radial (~6 MHz) fourni
par le RF, confinement axial faible (~33 kHz) a assurer par les electrodes DC.

## 6. Taux de chauffage (bruit de champ)

Un bruit electrique sur les electrodes cree un champ parasite E_noise qui
chauffe le mouvement de l'ion : n_dot = (q^2 / (4*m*hbar*w)) * S_E(w), ou S_E est
la densite spectrale du champ au voisinage de la frequence du mode. Le code
calcule S_E electrode par electrode via `individual_potential` et en deduit le
chauffage de chaque mode (section « heating » du rapport de l'agent).

## 7. Recapitulatif formules -> code

| Physique | Formule | Code |
|---|---|---|
| Coulomb | V = q/(4*pi*eps0*r) | base de tout |
| Arete planaire | atan(...) / 4pi | `edge_potential_expr` |
| Polygone | somme des aretes (angle solide) | `polygon_potential` |
| Pixel ponctuel | a*z/(2*pi*r^3) | `point_potential_expr` |
| Pseudo-potentiel RF | q|E_rf|^2/(4*m*Omega^2) | `System.pseudo_potential` |
| Eq. de Mathieu | a, q params de stabilite | `System.mathieu` |
| Frequences | w^2 = (q/m)*d2V/dx^2 | `System.modes` |
| Chauffage | n_dot ~ S_E(w) | `individual_potential` + rapport |
