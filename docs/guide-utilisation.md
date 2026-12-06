# Guide d'utilisation du package `electrode`

## 1. C'est quoi ?

`electrode` est une bibliotheque Python developpee par le groupe *ion storage* du NIST
(pour le calcul quantique a ions pièges). Elle sert a **concevoir et analyser des pieges
a ions a electrodes de surface** : des puces sur lesquelles des electrodes RF (radiofrequence)
et DC sont deposees, et qui pie gent un ion individuel au-dessus de la surface.

## 2. Ce que le code fait

1. **Modeliser la geometrie** : electrodes planaires en polygones 2D (`PolygonPixelElectrode`),
   approximation par points (`PointPixelElectrode`), grilles 3D (`GridElectrode`), import/export
   de layouts GDSII (format de fabrication des puces).
2. **Calculer le potentiel electrostatique** : formules analytiques du potentiel et du champ
   de chaque electrode (angles solides, loi de Biot-Savart electrostatique), accelerees en
   Cython/numba.
3. **Assembler un systeme de piege** (`System`) : applique les tensions, trouve le minimum de
   potentiel, calcule les frequences de piegeage, le pseudo-potentiel RF, les taux de chauffage.
4. **Optimiser le motif des electrodes** sous contraintes, via l'optimisation convexe (cvxopt).

## 3. Architecture (dossier `electrode/`)

| Fichier | Role |
|---|---|
| `system.py` | Coeur : assemble les electrodes, calcule potentiels, modes, optimisation |
| `electrode.py` | Types d'electrodes (polygones, points, grille, maillage) |
| `expressions.py` | Formules analytiques du potentiel/champ |
| `polygons.py` | Geometrie 2D + fichiers GDSII |
| `constraints.py`, `pattern_constraints.py` | Optimisation convexe (cvxopt) |
| `transformations.py` | Rotations / translations 3D |
| `saddle.py`, `adaptive.py`, `xic.py`, `utils.py`, `colors.py` | Outils numeriques divers |

## 4. Installation

```bash
git clone https://github.com/ridersss12-quan/electrode.git
cd electrode && git checkout vibe/trap-agent-23934f

# Debian/Ubuntu : environnement virtuel obligatoire
sudo apt install -y python3 python3-venv python3-full
python3 -m venv .venv && source .venv/bin/activate
pip install numpy scipy

# ou sans installation : PYTHONPATH=. python3 ton_script.py
```

Dependances optionnelles : `cvxopt` (optimisation), `shapely` (polygones),
`matplotlib`/`mayavi` (visualisation), `gdsii` (layouts GDS).

## 5. Exemple d'utilisation (piege « five-wire »)

```python
import numpy as np, scipy.constants as ct
from electrode import System, PolygonPixelElectrode

electrodes = [
    ("tl", [[(-5,5),(-5,2),(-1,2),(-1,5)]]),
    ("r",  [[(-5,2),(-5,1),(5,1),(5,2)], [(-5,-1),(5,-1),(5,-2),(-5,-2)]]),
    ("c",  [[(-5,1),(-5,-1),(5,-1),(5,1)]]),
]
s = System([PolygonPixelElectrode(name=n, paths=list(map(np.array, p)))
            for n, p in electrodes])

l = 30e-6                                  # echelle de longueur (m)
m, q = 25*ct.atomic_mass, ct.elementary_charge   # ion Mg-25
o = 2*np.pi*100e6                          # frequence RF (rad/s)
s["r"].rf = 20 * s.rf_scale(m, q, l, o)    # 20 V crete

x0 = s.minimum((0, 0, 1.), axis=(1, 2))    # centre du piege
for line in s.analyze_static(x0, axis=(1,2), m=m, q=q, l=l, o=o):
    print(line)                            # rapport complet
```

Le tutoriel complet (avec traces graphiques) est dans `examples/tutorial.py` et
`examples/tutorial.ipynb`.

## 6. L'agent `trap_agent.py`

L'agent fait cette analyse automatiquement en ligne de commande, avec export JSON/Markdown :

```bash
python3 trap_agent.py --ion mg25 --rf-voltage 20 --rf-freq-mhz 100 --length-um 30 \
    --json rapport.json --markdown rapport.md
```

### Geometrie arbitraire via un fichier JSON (`--geometry`)

Pour definir n'importe quel schema d'electrodes, ecrire un fichier JSON
(exemple fourni : `examples/seg3.json`, five-wire avec electrode centrale
segmentee en 3 DC) :

```json
{
  "electrodes": [
    {"name": "r",  "rf": 1.0, "paths": [[[-5, 1.5], [-5, 0.5], [5, 0.5], [5, 1.5]]]},
    {"name": "c2", "dc": 0.5, "paths": [[[-1.67, 0.5], [1.67, 0.5], [1.67, -0.5], [-1.67, -0.5]]]}
  ]
}
```

- chaque electrode = un nom + une liste de polygones (`paths`, liste de points `[x, y]`,
  en unites de l'echelle de longueur)
- `rf` : amplitude relative RF (mise a l'echelle par `--rf-voltage`) ; `dc` : tension DC en volts
- commande : `python3 trap_agent.py --geometry mon_schema.json --ion mg25 --axis 0,1,2`
- `--axis` : axes de recherche du minimum (`1,2` par defaut, `0,1,2` pour un piege 3D avec confinement axial)

Rapport produit : geometrie des electrodes, centre du piege, potentiel DC + pseudo-potentiel RF,
point selle, forces, modes normaux (approximation pseudo-potentiel **et** equations de Mathieu),
axes des modes avec angles d'Euler, taux de chauffage dus au bruit de champ electrique.

Ions disponibles : `--ion be9|mg25|ca40|sr88|yb171|ba138`.

## 7. Notes

- Le package date de ~2012 (Python 2/3, GPLv3+) : `trap_agent.py` inclut des shims de
  compatibilite numpy 2.x pour tourner sans modifier la bibliotheque.
- La recherche de point selle peut echouer sur un piege lineaire sans confinement axial DC
  (c'est physique, pas un bug).
